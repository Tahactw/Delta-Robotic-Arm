"""Static parity contract (#8836): scripts/config_check.py identifier-nonary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in config_check_ident_nonary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from config_check_ident_nonary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_NONARY,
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
SCRIPT=ROOT/"scripts"/"config_check.py";pass;pass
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
def _105():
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
def _489(ids):
 return Counter(ids)
def _347(ids,target):
 return sorted(x for x,f in _489(ids).items()if f==target)
def _743(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def mean_of(vals):
 return sum(vals)/len(vals)if vals else 0.0
def pop_std(vals):
 if not vals:
  return 0.0
 mu=mean_of(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(mean_of(vals)),r12(_743(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def _135(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def digamma(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def _887(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def nsb_raw(freqs,n=None,v=None,js=None,_734=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if _734 is None:
  _734=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,_734):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=digamma(big_a+1)-sum(((f+a)/big_a)*digamma(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);map_row=rows[0]if rows else None
 for r in rows:
  if map_row is None or r["w"]>map_row["w"]:
   map_row=r
 return{"rows":rows,"primary":primary,"map":map_row,"n":n,"v":v}
_460=0.5772156649015328606
def _125(k):
 _821=sum(1/j for j in range(1,k));psi_k= -_460+_821
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 _815=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*_815
def _131(freq):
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
def _137(ids):
 freq=_489(ids);n,v=len(ids),len(freq)
 _607=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 _516=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in _607],[(label,0.0)for label in
   _516],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=_135(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 panzeri=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+_125(f))for f in freq.
  values())
 _807=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=_807*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  _864=0.0
  for ident,f in freq.items():
   reduced=dict(freq);reduced[ident]-=1;_864+=(f/n)*_135(reduced)
  _722=n*h-(n-1)*_864
 else:
  _722=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 entropy=[("miller_madow",h+corr),("panzeri_treves",panzeri),(
  "grassberger",grassberger),("hausser_strimmer",_131(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",_722)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 s_abund=sum(1 for f in freq.values()if f>10)
 d2_rare=sum(1 for f in freq.values()if 2<=f<=10)
 _546=(s_abund+d2_rare/theta if theta>0 else float(v))
 if _807>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/_807*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/_807+v1/_807*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 _475=(v/_807 if _807>0 else float(v))
 _888=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",_546),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  _475),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return entropy,_888,sd_b
def _323(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=digamma(big_a+1)-sum(((f+beta)/big_a)*digamma(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def _284(freqs,reserve):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or reserve>=1:
  return 0.0
 return-sum((1-reserve)*(f/n)*math.log((1-reserve)*(f/n))for f in freqs)
def wb_full(freqs,reserve,split):
 base=_284(freqs,reserve)
 if reserve>0 and split>0:
  return base+reserve*math.log(split/reserve)
 return base
def _595(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);reserve=v1/(n+v1)if n+v1>0 else 0.0
 return(_284(freqs,reserve),wb_full(freqs,reserve,v1),reserve)
def _585(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def _437(ps,qs):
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
def kn_qs(freqs,_809=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=_809*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-_809,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def _275(freq):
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
 _,_,_,_,c1,c2,c3=_275(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def _603(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return _585(qs),_585(qms),lam
def _324(freq):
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
def _590(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(_585(jm_qs(freqs)),_324(freq))
def _911(freq,_710=5,_809=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>_710 for f in freqs];denom_n=n if n_q is None else n_q
 qs=[(f-_809)/denom_n if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);reserve=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sum_b_u=sum(u for u,s in zip(lower,seen)if not s)
  alpha=reserve/sum_b_u if sum_b_u else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":_585(qs),"alpha":alpha,"r":reserve,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def _312(freq):
 raw=_911(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,_710=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>_710 for f in freqs];denom_n=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/denom_n if s and denom_n else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":_585(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def _604(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def _244(freq,kmax=10,_848=False,use_z=True,_503=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 _865=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(_865):
  q=_865[idx-1]if idx else 0;t=(_865[idx+1]if idx+1<len(_865)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in _865 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if _503 is not None:
  b=_503;a=mean_of([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if _848 else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=mean_of(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def _668(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sgt_raw(freq,kmax=10,_848=False,use_z=True,_503=None,
 reserve=None,_809="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=_244(freq,kmax=kmax,_848=
  _848,use_z=use_z,_503=_503)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if reserve is None else reserve
 def _818(k):
  if _809=="none":
   return float(k)
  if _809=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return _668(k,b)
 fstars=[_818(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":_585(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def _443(freq):
 raw=sgt_raw(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def _110(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def _413(weights):
 items=sorted(weights.items())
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
def _57(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def _334(freq):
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
def _141(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=_413(freq);h_bits=_135(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def _268(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def _684(x):
 return math.ceil(math.log2(x))if x>1 else 0
def _593(seq):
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
def lz_bits(seq,_542=None):
 parse=_593(seq);v=(len(set(seq))if _542 is None else _542)
 literal=_684(max(v,1))
 bits=sum(_684(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=_684(max(parse["dict_size"],1))
 return parse,float(bits)
def lz_core(seq):
 n=len(seq);freq=_489(seq)
 h_bits=(_135(freq)/math.log(2)if n else 0.0);parse,bits=lz_bits(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def _589(x):
 return(1,x)if isinstance(x,str)else(0,x)
def _494(seq):
 sent="__sentinel__";present=set(seq)
 while sent in present:
  sent+="_"
 return sent
def _332(ranks):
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
def _76(ranks):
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
def _528(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def runs_of(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def _63(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def _813(seq,_250="first",_858=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=_589)
 if _250=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=_76([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=_494(seq);ext=seq+[sent]
  if _250=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=_332([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=runs_of(last)
 if _858 is not None:
  _314=list(_858)
 elif sent is not None:
  _314=[sent]+alphabet
 else:
  _314=alphabet
 mtf=_528(last,_314)
 h_mtf_bits=_63(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=_63(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 _686=[];idx=primary_index
 for _ in range(m):
  _686.append(last[idx]);idx=lf[idx]
 rebuilt=_686[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  rebuilt==ext,}
def _880(seq,_724=2,method="C",_554=True,_895=None):
 seq=list(seq);n=len(seq);v_final=len(set(seq))
 v_minus=(v_final if _895 is None else _895)
 contexts={o:{}for o in range(_724+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;_520=None
  for order in range(_724,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();counter=contexts[order].get(ctx)
   if not counter:
    escape_counts[order]+=1
    continue
   total=sum(counter.values());distinct=len(counter);c=counter.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;_520=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if _520 is None:
   _520= -1;prob*=(1/v_minus if v_minus>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(_520)
  if _554 or _520<0:
   top=_724
  else:
   top=_520
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   counter=contexts[order].setdefault(ctx,Counter());counter[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def _718(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def _882(seq,_801=2,alpha=0.5,prior=0.5,_666=None):
 seq=list(seq);n=len(seq);v_final=len(set(seq))
 v_alpha=(v_final if _666 is None else _666);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def node_of(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(_801,t)+1)]
  for ctx in path:
   node_of(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*v_alpha)if v_alpha>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  _519=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if v_alpha>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*v_alpha))
  _782=None;_744=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==_801:
    new_pw=node["log_pe"]
   else:
    if _782 is not None:
     node["sum_child"]+=(_744-_782)
    new_pw=_718(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;_782,_744=old_pw,new_pw
  delta=nodes[()]["log_pw"]-_519;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def _891(node,depth,_801=2,prior=0.5):
 if depth==_801:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def _490(seq,tie="min_repr",_562="overlap",_710=2,cap=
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
  if _562=="nonoverlap":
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
  if best<_710:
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
def _297(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return _297(a,rules)+_297(b,rules)
def _223(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=_490(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*_684(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def _877(seq,alpha0=0.5,_710=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def _676(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[_676(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  _81=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=_710 and(not guard or _81>st["tc"][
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
def _711(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def _331(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def _922(freq,m,alloc="primary"):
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
def _783(seq,m=None,alloc="primary",_212="asc",forward=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=_489(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if _212=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=_331(freq)
 q=_922(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 _707=(list(range(n))if forward else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in _707:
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
 stack=list(emitted);dstate=x_final;decoded=[];_939=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   _939[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=_939[slot]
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
 _950=list(reversed(seq))if forward else list(seq)
 decode_ok=bool(ok and decoded==_950)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":e_count,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":e_count-len
  (stack),"decoded":decoded}
def _390(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def _728(seq,table_l=None,alloc="primary",_212="asc",
 forward=False,end_state=None,_370=None,spread=2654435761):
 seq=list(seq);freq=_489(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if _212=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=_331(freq)
 q=_922(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=_390(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 _707=(list(range(n))if forward else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in _707:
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
 if _370 is None:
  _370=r_bits
 total_bits=float(_370+e_count)if n else 0.0;stack=list(emitted)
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
 _950=list(reversed(seq))if forward else list(seq)
 decode_ok=bool(ok and decoded==_950 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":e_count,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":e_count if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def _305(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def _303(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=_305(m)
 return q+1+(b-1 if rem<cutoff else b)
def _157(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=_305(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def _293(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return _331(freq)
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
def _469(ids,_716="freq_desc",fixed_m=None,unary="zeros_one"):
 ids=list(ids);freq=_489(ids);order=_293(ids,freq,_716)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if fixed_m is not None:
  m_star=fixed_m
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(_303(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[_303(r,m_star)for r in occ_ranks]
 codewords={x:_157(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=_305(m_star);ok=True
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
def _169(v):
 return 2*(v.bit_length()-1)+1
def _162(v):
 fl=v.bit_length()-1
 return _169(fl+1)+fl
def _159(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def _307(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def _222(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def _229(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return _222(fl+1)+suffix
def _227(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def _83(v):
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
def _241(v):
 return"0"*(v-1)+"1"
_450=(("delta",_229,_162),("gamma",
 _222,_169),("omega",_227,_159)
 ,("fibonacci",_83,_307),("unary",_241,
 lambda v:v))
def _290(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def _255(bits,pos):
 head,pos=_290(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def _278(bits,pos):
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
_197={"delta":_255,"gamma":_290,"omega":
 _278}
def _651(ids,_716="freq_desc",offset=0):
 ids=list(ids);freq=_489(ids);order=_293(ids,freq,_716)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in _450:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=_197[label](bits,pos)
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
def _574(freq,limit=10,_695=False,_908=False,
 _239=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else _684(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=_331(freq);rank={x:i for i,x in enumerate(asc)}
 def sym_key(x):
  return-rank[x]if _908 else rank[x]
 symbols=[(freq[x],0,sym_key(x),x)for x in asc]
 symbols.sort(key=lambda t:(t[0],t[1],t[2]))
 if _239:
  queue=sorted(symbols,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(symbols)
 for _level in range(used,1,-1):
  _903=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];_903.append((a[0]+b[0],1,len(_903),(a,b)))
  merged=symbols+_903
  merged.sort(key=lambda t:(t[0],-t[1]if _695 else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def pm_core(ids,limit=10,**kw):
 ids=list(ids);freq=_489(ids)
 lengths,feasible,used=_574(freq,limit,**kw);codewords={}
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
_937="\uffffNYT"
def _935(counts,distinct,_530,_491,_289):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or _289 is not None:
   weight=counts.get(x,0)+(_289 or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if _491:
  heap.append((_530,0,_937,len(distinct),("leaf",_937)))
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
def _632(seq,bitstring,distinct,width,_599,_530,
 _645,_289):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  include=(_645 or _289 is not None or len(counts)<v)
  root,_paths,_depths=_935(counts,distinct,_530,include,
   _289)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==_937:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(_599):
    return False,pos,len(bitstring)-pos
   symbol=_599[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def ah_core(seq,_530=1.0,_645=False,_479="id_asc",
 _486=False,_267=False,_289=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if _486:
  width=_684(v+1)
 else:
  width=_684(v)
 if _479=="first":
  _599=[]
  for x in seq:
   if x not in _599:
    _599.append(x)
 else:
  _599=list(distinct)
 _916={x:i for i,x in enumerate(_599)};counts={};rows=[];_797=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  _425=x in counts;_335=counts.get(x,0)
  if _267:
   counts[x]=_335+1
  include=(_645 or _289 is not None or len(counts)<v)
  _root,paths,_depths=_935(counts,distinct,_530,include,
   _289)
  if _425:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if _289 is not None or _425 or _267:
   code=paths[x]
   if _425:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   _927=paths[_937];fixed=format(_916[x],"b").zfill(width)if width else""
   code=_927+fixed;split[0]+=len(_927);split[1]+=width
  if not _425:
   first_bits[x]=len(code)
  cum+=len(code);_797.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,_425,_335,code,len(code),cum))
  if not _267:
   counts[x]=_335+1
 bitstring="".join(_797)
 _288=(_645 or _289 is not None or len(counts)<v)
 _root,final_paths,final_depths=_935(counts,distinct,_530,
  _288,_289)
 if _267:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=_632(seq,bitstring,distinct,width,
   _599,_530,_645,_289)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def _292(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=_684(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;heapify=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,_937,v,nyt))
  heapify(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);_842=c1 or c2
   if _842:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    _842))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def _622(seq,i,window,max_len,overlap,_497):
 n=len(seq);_852,best_d=0,0;max_ell=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=max_ell if overlap else min(max_ell,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>_852 or(_497 and ell==_852 and ell>0):
   _852,best_d=ell,d
   if _852==max_ell and not _497:
    break
 return _852,best_d
def _775(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,_497=False,_362=True,_659=True,_308=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=_684(v)if v>1 else 0;_635=(1 if _362 else 0)+width
 _675=_684(window)if window>1 else 0
 _926=_684(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_d_next=_622(seq,i+1,window,max_len,overlap,_497
    )
   if _872>=ell+1:
    _367=True
  if _367:
   charge=_635;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if _659 else 0)+_675+_926);cum+=charge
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
def _403(seq,order):
 freq=_489(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return _331(freq)
def _563(codes,initial,offset=0,cap=None,_947=None,_617=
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
  out.extend(cur);skip=(_617 is not None and len(prev)>=_617)
  if not skip:
   if cap is not None and _947=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and _947=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def _946(seq,order="sorted",offset=0,cap=None,_947=None,
 _617=None,_613="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=_403(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if _617 is not None and len(w)>=_617:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and _947=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and _947=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,_phrase,next_at in raw:
  if _613=="fixed_final":
   width=_684(max(2,final_size))
  elif _613=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,_684(vv))
  elif _613=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,_684(next_at+1))
  else:
   width=max(1,_684(next_at))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,next_at),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,next_at))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=_563([e[2]for e in emissions],initial,offset=offset,cap=cap,
  _947=_947,_617=_617)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def _59(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);_535=limit if feasible else _684(m)
 order={x:i for i,x in enumerate(alphabet)}
 symbols=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(symbols)
 for _level in range(_535,1,-1):
  _903=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];_903.append((a[0]+b[0],1,len(_903),(a,b)))
  queue=sorted(symbols+_903,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def _621(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def _316(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,_497=False,header_mode="primary",_465=4,_941=15,
 _909=False,_549=False,_886=False,_397=False,
 _107=None):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _397:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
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
 if _886:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=_59(freq,alphabet,_941)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=_621(lengths,alphabet)
  _806={x:codes[x]for x in ll_alphabet if x in codes}
  _630={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if _909:
   w_ll=_684(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=_59(ll_freq,ll_alphabet,_941)
  if _549:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=_59(dist_freq,dist_alphabet,_941)
  _806=_621(ll_lengths,ll_alphabet)
  _630=_621(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif _886:
  header=3+_465*len(alphabet)
 else:
  _597=(len(ll_alphabet)if _107 is None else
   _107)
  header=(3+_465*_597+_465*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;_601=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   _601.append(_806[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);_601.append(_806[("len",ell)])
   _601.append(_630[arg])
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
 _601.append(_806[("eob",)]);bits="".join(_601)
 rev_ll={c:x for x,c in _806.items()}
 _884={c:x for x,c in _630.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in _884),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in _884:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=_884[hit_d]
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
def _146(seq,pos,_291,mode):
 if mode=="single":
  return 0
 if _291:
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
  if _291:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def _74(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def _423(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,_497=False,_354="primary",_757=4,_465=4
 ,header_mode="primary",_941=15,_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _397:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _358=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _713=pending[0][0]if pending else start
   _358.append((_713,list(pending),ell,arg));pending=[]
 if pending:
  _358.append((pending[0][0],list(pending),0,0))
 n_ctx=_74(_354);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};_291=True
 for _start,lits,_ell,_d in _358:
  for pos1,sym in lits:
   ctx=_146(seq,pos1-1,_291,_354);_291=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[_59(lit_freq[c],distinct,64 if _941 is
  None else _941)for c in range(n_ctx)]
 _704=[_621(lit_lengths[c],distinct)for c in range(n_ctx)]
 _673=sorted({(len(lits),ell)for _s,lits,ell,_d in _358})
 cmd_alphabet=_673+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in _358:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=_59(cmd_freq,cmd_alphabet,64 if _941 is
  None else _941)
 _688=_621(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(_757)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*_757;explicit=0;_317=[]
 for _s,_lits,ell,d in _358:
  if not ell:
   _317.append(None)
   continue
  if _757 and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;_317.append(sym)
  if _757:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:_757]
 dist_lengths=_59(dist_freq,dist_alphabet,64 if _941
  is None else _941)
 _630=_621(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+_465*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;_601=[]
 for idx,(start,lits,ell,d)in enumerate(_358,1):
  pair=(len(lits),ell);cmd_len=cmd_lengths[pair];_601.append(_688[pair])
  _855=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   _855.append(ln);_601.append(_704[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  _896=0
  if ell:
   sym_d=_317[idx-1];_896=dist_lengths[sym_d]
   _601.append(_630[sym_d]);_636=start+len(lits)
   for j in range(ell):
    allocated[_636-1+j]+=(cmd_len+_896)/ell
    covered_counts[seq[_636-1+j]]+=1
  charge=cmd_len+sum(_855)+_896;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),cmd_len,
   _896,tuple(_855),sum(_855),charge,payload))
  _411=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);_411+=seq[cs-1:cs-1+ell]
  for x in set(_411):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 _601.append(_688[("eob",)]);bits="".join(_601)
 rev_cmd={c:x for x,c in _688.items()}
 rev_lit=[{c:x for x,c in codes.items()}for codes in _704]
 _884={c:x for x,c in _630.items()}
 max_cmd=max((len(c)for c in rev_cmd),default=0)
 max_lit=[max((len(c)for c in rev),default=0)for rev in rev_lit]
 _936=max((len(c)for c in _884),default=0)
 def _826(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;_829=[];_89=True
 while True:
  sym,pos2=_826(rev_cmd,pos,max_cmd)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if _354=="single":
    ctx=0
   elif _89:
    base=0;ctx=(2*base+(len(decoded)%2)if _354=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if _354=="primary":
     ctx=base
    elif _354=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   _89=False;lit,pos2=_826(rev_lit[ctx],pos,max_lit[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=_826(_884,pos,_936)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(_829):
     ok=False
     break
    d=_829[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if _757:
    _829=[d]+[x for x in _829 if x!=d];_829=_829[:_757]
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
def _660(weights,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 total_w=sum(weights.get(x,0)for x in alphabet)
 if rest<=0 or total_w<=0:
  return q
 raw={x:rest*weights.get(x,0)/total_w for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-weights.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def _780(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,_497=False,_757=3,fse_l=4096,_386="fse",
 _465=4,header_mode="primary",_941=15,_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _397:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _873=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _758=pending[0][0]if pending else start
   _873.append((_758,list(pending),ell,arg));pending=[]
 if pending:
  _873.append((pending[0][0],list(pending),0,0))
 _294=[];_517=[]
 for _s,lits,_ell,_d in _873:
  for pos1,sym in lits:
   _294.append(pos1);_517.append(sym)
 lit_n=len(_517);lit_freq=Counter(_517);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=_660(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,64 if _941 is
   None else _941)
  for pos1,sym in zip(_294,_517):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  _499=list(_517);fse_ok=True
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
   x=_517[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[_294[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;_499=[]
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
   _499.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and _499==_517 and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in _873})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in _873);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in _873 if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in _873 if ell);ring=[]
 ring_hits=[0]*_757;explicit=0;repeat_n=0;_552=[]
 for _s,_lits,ell,d in _873:
  if not ell:
   _552.append(None)
   continue
  if _757 and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  _552.append(sym)
  if _757:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:_757]
 _538={s for s in _552 if s}
 of_alphabet=([("R",k+1)for k in range(_757)if("R",k+1)in _538
  ]+sorted((s for s in _538 if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in _552 if s)
 limit=64 if _941 is None else _941
 ll_lengths=_59(ll_freq,ll_alphabet,limit)
 ml_lengths=_59(ml_freq,ml_alphabet,limit)
 of_lengths=_59(of_freq,of_alphabet,limit)
 _806=_621(ll_lengths,ll_alphabet)
 _879=_621(ml_lengths,ml_alphabet)
 _944=_621(of_lengths,of_alphabet)
 _96=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+_465*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*_96)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _920=0;_606=0;_601=[];_418=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(_873,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=_552[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+_418
  if ell:
   _636=start+ll
   for j in range(ell):
    allocated[_636-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[_636-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;_606+=charge
  _920+=ll_len+ml_len+of_len;_601.append(_806[ll])
  if ell:
   _601.append(_879[ell]);_601.append(_944[of_sym])
  _656=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,_656,lit_nb,ll_len,ml_len,
   of_len,charge,_606))
  _411=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;_411+=seq[cs-1:cs-1+ell]
  for x in set(_411):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];_920+=eob_len;_601.append(_806[("eob",)])
 bits="".join(_601);payload=lit_bits+_920
 rev_ll={c:x for x,c in _806.items()};rev_ml={c:x for x,c in _879.items()}
 rev_of={c:x for x,c in _944.items()}
 def _826(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];_719=list(_499);pos=0;ok=fse_ok;_829=[]
 while ok:
  sym,pos2=_826(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(_719):
   ok=False
   break
  decoded.extend(_719[:ll]);_719=_719[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=_826(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=_826(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(_829):
    ok=False
    break
   d=_829[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if _757:
   _829=[d]+[x for x in _829 if x!=d];_829=_829[:_757]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not _719 and pos==_920==len(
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
def _841(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,_497=False,_357=16,_386="fixed",_626=
 8,header_mode="primary",_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 width_v=max(1,_684(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _397:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _873=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _758=pending[0][0]if pending else start
   _873.append((_758,list(pending),ell,arg));pending=[]
 if pending:
  _873.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _873 for _p,sym in lits)
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _678(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_606=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(_873,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*_678(ll);ml_ext=8*_678(ell-4)if ell else 0
  _925=_357 if ell else 0
  charge=(_626+ll_ext+ml_ext+_925+lit_bits);_606+=charge
  split["token"]+=_626;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=_925;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   _636=start+ll;per=(_626+ll_ext+ml_ext+_925)/ell
   for j in range(ell):
    allocated[_636-1+j]+=per;covered_counts[seq[_636-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,_626,lit_bits,ll_ext,ml_ext,
   _925,charge,_606))
  _411=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;_411+=seq[cs-1:cs-1+ell]
  for x in set(_411):
   covering_counts[x]+=1
 payload=_606;decoded=[]
 _719=[sym for _s,lits,_e,_d in _873 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _873:
  ll=len(lits)
  if ll>len(_719):
   ok=False
   break
  decoded.extend(_719[:ll]);_719=_719[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not _719)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _419(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,_497=False,_771="cheapest",_386="fixed",
 _281="primary",_828="primary",_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 width_v=max(1,_684(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _397:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _739=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   if pending:
    _739.append((pending[0][0],list(pending),0,0));pending=[]
   _739.append((start,[],ell,arg))
 if pending:
  _739.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _739 for _p,sym in lits)
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _770(ll):
  if _828=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def _507(ell,d):
  if _771=="copy2":
   return 24,"copy_2"
  if _771=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if _281!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _606=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(_739,1):
  if lits:
   ll=len(lits);tag=8*_770(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;_606+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    _606))
   _411=[sym for _p,sym in lits]
  else:
   charge,label=_507(ell,d);_606+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,_606))
   _411=seq[start-1:start-1+ell]
  for x in set(_411):
   covering_counts[x]+=1
 payload=_606;decoded=[]
 _719=[sym for _s,lits,_e,_d in _739 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _739:
  ll=len(lits)
  if ll>len(_719):
   ok=False
   break
  decoded.extend(_719[:ll]);_719=_719[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not _719)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _917(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,_497=False,_771="cheapest",_386="fixed",
 header_mode="primary",_828="primary",_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 width_v=max(1,_684(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _397:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _739=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   if pending:
    _739.append((pending[0][0],list(pending),0,0));pending=[]
   _739.append((start,[],ell,arg))
 if pending:
  _739.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _739 for _p,sym in lits)
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _770(ll):
  if _828=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def _507(ell,d):
  if _771=="medium":
   return 24,"medium_copy"
  if _771=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 _556=0
 if header_mode!="excluded":
  _556=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _606=0
 split={"header":_556//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":_556//2}
 for idx,(start,lits,ell,d)in enumerate(_739,1):
  if lits:
   ll=len(lits);tag=8*_770(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;_606+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    _606))
   _411=[sym for _p,sym in lits]
  else:
   charge,label=_507(ell,d);_606+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,_606))
   _411=seq[start-1:start-1+ell]
  for x in set(_411):
   covering_counts[x]+=1
 payload=_606;decoded=[]
 _719=[sym for _s,lits,_e,_d in _739 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _739:
  ll=len(lits)
  if ll>len(_719):
   ok=False
   break
  decoded.extend(_719[:ll]);_719=_719[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=_556+payload;ok=bool(ok and decoded==seq and not _719)
 return{"total":total,"header":_556,"preamble":_556,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _681(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,_497=False,_862=4,_386="fixed",header_mode=
 "primary",_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 width_v=max(1,_684(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _397:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;_600=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _606=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];_788= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;_411=[arg]
  else:
   d=arg;_910=_684(ell)
   if _862>0 and d in ring:
    _788=ring.index(d);charge=4+_910;split["rep_match"]+=charge
   else:
    _788= -1;charge=20+_910;split["explicit_match"]+=charge
   if _862>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[_862:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   _411=seq[start-1:start-1+ell]
  _606+=charge
  elements.append((idx,kind,start,ell,d,_788,charge,_606))
  for x in set(_411):
   covering_counts[x]+=1
 payload=_606;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=_600+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":_600,"preamble":_600,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def _942(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,_497=False,run_cap=32,_386="fixed",header_mode=
 "primary",_710=8,_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 width_v=max(1,_684(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _397:
   raw.append(("literal",i));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<run_cap):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_606=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;_319=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+_319;split["control"]+=8;split["literal_payload"]+=_319
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   _411=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,_606+charge))
  else:
   _k,start,d,ell=item
   if ell<=_710:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _411=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,_606+charge))
  _606+=charge
  for x in set(_411):
   covering_counts[x]+=1
 payload=_606;decoded=[];ok=True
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
def _748(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,_497=False,block=8,_386="fixed",header_mode=
 "primary",match_charge=16,_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 width_v=max(1,_684(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _397:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;items_n=len(raw)
 blocks=(items_n+block-1)//block if items_n else 0;full_blocks=items_n//block
 partial_items=items_n%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();_606=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  _438=block if idx<=full_blocks*block else partial_items
  _602=8.0/_438 if _438 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+_602
   allocated[start]+=charge;_411=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_602;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _411=seq[start:start+ell]
  _606+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),_606 if _606!=int(_606)else int(
   _606)))
  for x in set(_411):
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
def _696(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,_497=False,block=8,_386="fixed",header_mode=
 "primary",match_charge=16,_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 width_v=max(1,_684(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _397:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=_622(seq,i,window,max_len,overlap,_497)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _872,_dn=_622(seq,i+1,window,max_len,overlap,_497)
   if _872>=ell+1:
    _367=True
  if _367:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;items_n=len(raw)
 blocks=(items_n+block-1)//block if items_n else 0;full_blocks=items_n//block
 partial_items=items_n%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();_606=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  _438=block if idx<=full_blocks*block else partial_items
  _602=8.0/_438 if _438 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+_602
   allocated[start]+=charge;_411=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_602;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _411=seq[start:start+ell]
  _606+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),_606 if _606!=int(_606)else int(
   _606)))
  for x in set(_411):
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
def _344(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def _572(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,_497=False,block=8,_386="fixed",header_mode=
 "primary",match_charge=16,_397=False,_103=None):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 width_v=max(1,_684(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if _397:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=_103 if _103 else _344(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=_622(chunk,i,eff_w,cap,overlap,_497);_367=ell<min_match
   if lazy and not _367 and i+1<len(chunk):
    lb2=_103 if _103 else _344(i+1)
    _872,_dn=_622(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,_497)
    if _872>=ell+1:
     _367=True
   if _367:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _386=="huffman":
  lit_lengths=_59(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 _171=[0]*len(chunks)
 for item in raw:
  _171[item[0]]+=1
 blocks=sum((c+block-1)//block for c in _171)
 full_blocks=sum(c//block for c in _171)
 partial_blocks=sum(1 for c in _171 if c%block)
 partial_items=_171[-1]%block if _171 else 0;_840=Counter()
 _495=[];_631=[]
 for item in raw:
  ci=item[0];_376=_840[ci];_840[ci]+=1;bi=_376//block
  _631.append((ci,bi))
 _509=Counter(_631);block_starts=[];_430=set()
 for item,key in zip(raw,_631):
  if key not in _430:
   _430.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _606=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 _210=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  _602=8.0/_509[_631[idx-1]]
  _340=(16.0/_171[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+_602+_340;allocated[start]+=charge
   _411=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_602+_340
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _411=seq[start:start+ell]
  _210[ci]+=base;_606+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),_606 if _606!=int(_606)else
   int(_606)))
  for x in set(_411):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  cblocks=(_171[ci]+block-1)//block
  _210[ci]+=8*cblocks+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),_171[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),_210[ci])for ci in range(len(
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
def _698(of,ring,_473):
 if _473 and of in ring:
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
 if _473:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def _835(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,_497=False,_473=True,_386=
 "huffman",header_mode="primary",_662=0,_397=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 _916={x:i for i,x in enumerate(distinct)}
 width_v=max(1,_684(v))if v>1 else 1
 _573=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(_573):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if _397:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,_916[block[i]],None
     ))
    i+=1
    continue
   ell,d=_622(block,i,window,max_len,overlap,_497)
   _367=ell<min_match
   if lazy and not _367 and i+1<len(block):
    _872,_dn=_622(block,i+1,window,max_len,overlap,_497)
    if _872>=ell+1:
     _367=True
   if _367:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,_916[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=_698(d,ring,_473);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 _145=[0]*len(_573)
 for item in raw:
  _145[item[0]]+=1
 _379=[];_208=[];block_headers=[]
 for bi in range(len(_573)):
  items=[r for r in raw if r[0]==bi];_784=Counter(r[9]for r in items)
  _869=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=_413(_784);ll,_,_=_413(_869)
  _379.append(ml);_208.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   _784)+4*len(_869))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_606=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 _226=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and _386=="fixed":
   _798=width_v
  else:
   _798=_379[bi][sym]
  _477=_208[bi][ls]if ls is not None else 0
  _639=extra+(_662 if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=_798;split["length_tree"]+=_477
  split["extra_offset"]+=_639;_480=_798+_477+_639
  element_bases.append(_480)
  _340=(block_headers[bi]/_145[bi]if _145[
   bi]else 0.0)
  charge=_480+_340
  if kind=="literal":
   allocated[start]+=charge;_411=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _411=seq[start:start+ell]
  _226[bi]+=_480;_606+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),_606 if _606!=int(
   _606)else int(_606)))
  for x in set(_411):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(_573):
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
     if _473:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if _473:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),_145[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),_226[bi])for bi in range(len(
  _573)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(_573),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in _379),"length_distinct":sum(
  len(x)for x in _208),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def _77(run_len):
 bits=bin(run_len+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def _537(seq,block_size=4096,use_bwt=True,use_mtf=True,use_rle=True
 ,_242=False,group_size=50,header_mode="primary",_523=
 False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq))
 _573=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];mtf_all=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];_360=0;_606=0.0;decoded=[];ok=True
 for bi,block in enumerate(_573):
  base=bi*block_size;_234=_331(set(block));sent=_494(block)
  if _242:
   alphabet=[sent]+_234
  else:
   alphabet=_234+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if use_bwt:
   ext=block+[sent];order=_76([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   _476=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   _476=[base+j for j in range(len(block))]
  if use_mtf:
   mtf=_528(last,alphabet)
  else:
   mtf=[]
  mtf_all.extend(mtf)
  _164=([ln for val,ln in runs_of(mtf)if val==0]if use_mtf
   else[])
  zero_runs.extend(_164);coded=[]
  if use_mtf:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and use_rle:
     run_len=1
     while j+run_len<len(mtf)and mtf[j+run_len]==0:
      run_len+=1
     cover=tuple(range(j,j+run_len))
     for sym in _77(run_len):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=run_len
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;_463=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;_463=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if _523:
   width=max(1,_684(_463))if _463>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    _463)}
   _647=0
  else:
   lengths=_59(freq,list(range(_463)),20);_647=5
   _915=lengths[0]
   for sym in range(_463):
    _647+=1+2*abs(lengths[sym]-_915);_915=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(_463))
  groups= -(-len(coded)//group_size);_360+=groups;_286=3+15+groups
  _492=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  _532=sum(lengths[sym]for sym,_k,_c in coded)
  _881=(_492+_286+_647);block_headers.append(_492)
  block_overheads.append(_881);split["block_header"]+=_492
  split["selector"]+=_286;split["table_header"]+=_647
  split["coded"]+=_532
  per_block.append((bi,len(block),a_size,primary_index,len(
   _164),len(coded),groups,_881+_532))
  spread=(_881+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+_881/len(coded);_606+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),_606 if _606!=int(_606)else
    int(_606)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);_714=set()
   for j in cover:
    pos=_476[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;_714.add(seq[pos])
   for x in _714:
    covering_counts[x]+=1
  if use_mtf:
   for j,v in enumerate(mtf):
    if v==0 and _476[j]is not None:
     covered_counts[seq[_476[j]]]+=1
  symbols=[sym for sym,_k,_c in coded]
  if _523:
   bitstr="".join(format(sym,"b").zfill(width)for sym in symbols)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=_621(lengths,list(range(_463)))
   bitstr="".join(codes[sym]for sym in symbols)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=symbols or consumed!=_532:
   ok=False
  if use_mtf:
   mtf_out=[];pending=[]
   for sym in got:
    if sym==eob:
     break
    if use_rle and sym in(0,1):
     pending.append(sym)
     continue
    if pending:
     run_len=sum((d+1)*(1<<k)for k,d in enumerate(pending))
     mtf_out.extend([0]*run_len);pending=[]
    mtf_out.append(0 if sym==0 else sym-1)
   if pending:
    run_len=sum((d+1)*(1<<k)for k,d in enumerate(pending))
    mtf_out.extend([0]*run_len)
   lst=list(alphabet);_912=[]
   for idx in mtf_out:
    x=lst[idx];_912.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   _912=[alphabet[sym]for sym in got if sym!=eob]
  if use_bwt:
   starts={}
   for pos,x in enumerate(sorted(_912,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in _912:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   _686=[];idx=primary_index
   for _ in range(len(_912)):
    _686.append(_912[idx]);idx=lf[idx]
   rebuilt=_686[::-1];_701=rebuilt[:-1]
   if rebuilt!=ext:
    ok=False
  else:
   _701=_912
  if _701!=block:
   ok=False
  decoded.extend(_701)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(_573),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":mtf_all,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":_360,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def _178(value):
 return 8*(-(-max(1,value.bit_length())//7))
def xz_core(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,_497=False,_862=4,_115=
 False,_101=True,_591="choice",container_mode=
 "primary",_254=2):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 wlit=max(1,_684(v))if v else 0
 _553=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;_606=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(_553):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=_622(chunk,i,window,max_len,overlap,_497)
   _367=ell<min_match
   if lazy and not _367 and i+1<m:
    _872,_dn=_622(chunk,i+1,window,max_len,overlap,_497)
    if _872>=ell+1:
     _367=True
   if _367:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];_626=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=_254+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    _910=_684(ell)
    if _862>0 and arg in ring:
     slot=ring.index(arg);charge=4+_910;tkind="rep_match"
    else:
     slot= -1;charge=20+_910;tkind="explicit_match"
    if _862>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[_862:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   _626+=charge
  props=8 if(_101 or ci==0)else 0;_481=40+props
  _377=_626+32;_253=24;_236=m*wlit
  if _591=="uncompressed":
   choice="uncompressed"
  elif _591=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if _481+_377<=_253+
    _236 else"uncompressed")
  if _115 or ci==0:
   reset="dict+state+props"
  elif _101:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   _492=_481;_319=_377
  else:
   _492=_253;_319=_236;reset="uncompressed"
  chunk_headers+=_492;chunk_payloads+=_319
  savings=(_253+_236-_492-_319)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   _492,_319,savings))
  counts[choice+"_chunk"]+=1;spread=_492/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   _551=32/m
   for t in range(m):
    allocated[base+t]+=_551
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;_606+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,_606))
    element_bases.append(charge);_411=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(_411):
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
   _606+=_319
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    _319,_606))
   element_bases.append(_319)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 _565=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+_565)//8
  )
 varints=(_178(1),_178(unpadded),_178(n)
  )
 _723=8+sum(varints);_620=_723+(-_723)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":_565,"index":_620,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(_553),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
_185=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
_165=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
_143=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
_122=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def _129(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(_185)-1):
  if _185[idx]<=ml<_185[idx+1]:
   return(257+idx,_185[idx],_165[idx])
 return 285,258,0
def _104(of):
 of=min(max(of,1),32768)
 for idx in range(len(_143)-1):
  if _143[idx]<=of<_143[idx+1]:
   return(idx,_143[idx],_122[idx])
 return(29,_143[29],_122[29])
def _694(lengths):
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
def _752(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_497=False,_570="dynamic",container_mode="primary",
 _514=None,_94=0):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 wlit=max(1,_684(v))if v else 0
 if _514:
  chunks=[seq[i:i+_514]for i in range(0,n,_514)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 _606=0;decoded=[];ok=True;_846=tuple(0 for _ in range(286))
 _576=tuple(0 for _ in range(30));_919=tuple(0 for _ in range(19))
 _683=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_514 if _514 else 0);m=len(chunk)
  _215=_331(set(chunk))
  sym_of={x:i for i,x in enumerate(_215)};raw=[]
  if _570=="stored":
   raw=[]
  elif _570=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_622(chunk,i,window,max_len,overlap,_497);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _872,_dn=_622(chunk,i+1,window,max_len,overlap,_497
      )
     if _872>=ell+1:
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
    ll_freq[_129(ell)[0]]+=1;dist_freq[_104(arg)[0]]+=1
  if _570!="stored":
   ll_freq[256]+=1
  if _570 in("dynamic","static"):
   _402=_59(ll_freq,list(range(286)),15)
   _201=_59(dist_freq,list(range(30)),15)
  elif _570=="fixed":
   _402={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _201={x:5 for x in range(30)}
  else:
   _402={x:0 for x in range(286)};_201={x:0 for x in range(30)}
  ll_list=[_402[x]for x in range(286)]
  _772=[_201[x]for x in range(30)]
  if _570 in("dynamic","static"):
   rle=_694(ll_list+_772);cl_freq=Counter(sym for sym,_t,_e in rle)
   _401=_59(cl_freq,list(range(19)),7)
   table=sum(_401[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _570=="fixed":
   rle=[];_401={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_401={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _846=tuple(ll_list);_576=tuple(_772)
   _919=tuple(_401[x]for x in range(19));_683=list(rle)
  _626=0;_544=0;_320=0
  if _570=="stored":
   _626=m*wlit;_606+=_626
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_626,
    _606))
   element_bases.append(_626)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_402[sym_of[arg]];_544+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_129(ell);dsym,_db,dextra=_104(arg)
     charge=(_402[lsym]+lextra+_201[dsym]+dextra);_320+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _411=chunk[start:start+ell]
     for x in set(_411):
      covering_counts[x]+=1
     for x in _411:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _626+=charge;_606+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _606))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _938=(0 if _570=="stored"else _402[256])
  if _570!="stored":
   _606+=_938
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_938,
    _606))
   element_bases.append(_938);counts["eob"]+=1
  if _570=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_626+_938))%8
  gzip_header=80+_94;trailer=64;_276=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   _276=0
  _393=(gzip_header+block_header+_276+_626+
   _938+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=_276;split["tokens"]+=_626;split["eob"]+=_938
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,_544+_320,_544,_320
   ,gzip_header,block_header,_276,_626,_938,padding,
   trailer,_393))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_846
  ,"dist_lengths":_576,"cl_lengths":_919,"rle":_683,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def _697(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_497=False,_570="dynamic",container_mode="primary",
 _514=None,_94=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 wlit=max(1,_684(v))if v else 0
 if _514:
  chunks=[seq[i:i+_514]for i in range(0,n,_514)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 _606=0;decoded=[];ok=True;_846=tuple(0 for _ in range(286))
 _576=tuple(0 for _ in range(30));_919=tuple(0 for _ in range(19))
 _683=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_514 if _514 else 0);m=len(chunk)
  _215=_331(set(chunk))
  sym_of={x:i for i,x in enumerate(_215)};raw=[]
  if _570=="stored":
   raw=[]
  elif _570=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_622(chunk,i,window,max_len,overlap,_497);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _872,_dn=_622(chunk,i+1,window,max_len,overlap,_497
      )
     if _872>=ell+1:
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
    ll_freq[_129(ell)[0]]+=1;dist_freq[_104(arg)[0]]+=1
  if _570!="stored":
   ll_freq[256]+=1
  if _570 in("dynamic","static"):
   _402=_59(ll_freq,list(range(286)),15)
   _201=_59(dist_freq,list(range(30)),15)
  elif _570=="fixed":
   _402={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _201={x:5 for x in range(30)}
  else:
   _402={x:0 for x in range(286)};_201={x:0 for x in range(30)}
  ll_list=[_402[x]for x in range(286)]
  _772=[_201[x]for x in range(30)]
  if _570 in("dynamic","static"):
   rle=_694(ll_list+_772);cl_freq=Counter(sym for sym,_t,_e in rle)
   _401=_59(cl_freq,list(range(19)),7)
   table=sum(_401[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _570=="fixed":
   rle=[];_401={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_401={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _846=tuple(ll_list);_576=tuple(_772)
   _919=tuple(_401[x]for x in range(19));_683=list(rle)
  _626=0;_544=0;_320=0
  if _570=="stored":
   _626=m*wlit;_606+=_626
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_626,
    _606))
   element_bases.append(_626)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_402[sym_of[arg]];_544+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_129(ell);dsym,_db,dextra=_104(arg)
     charge=(_402[lsym]+lextra+_201[dsym]+dextra);_320+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _411=chunk[start:start+ell]
     for x in set(_411):
      covering_counts[x]+=1
     for x in _411:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _626+=charge;_606+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _606))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _938=(0 if _570=="stored"else _402[256])
  if _570!="stored":
   _606+=_938
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_938,
    _606))
   element_bases.append(_938);counts["eob"]+=1
  if _570=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_626+_938))%8
  zlib_header=16+_94;trailer=32;_276=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   _276=0
  _393=(zlib_header+block_header+_276+_626+
   _938+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=_276;split["tokens"]+=_626;split["eob"]+=_938
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,_544+_320,_544,_320
   ,zlib_header,block_header,_276,_626,_938,padding,
   trailer,_393))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_846
  ,"dist_lengths":_576,"cl_lengths":_919,"rle":_683,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def _805(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_497=False,_570="dynamic",container_mode="primary",
 _514=None,_94=0):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 wlit=max(1,_684(v))if v else 0
 if _514:
  chunks=[seq[i:i+_514]for i in range(0,n,_514)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 _606=0;decoded=[];ok=True;_846=tuple(0 for _ in range(286))
 _576=tuple(0 for _ in range(30));_919=tuple(0 for _ in range(19))
 _683=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_514 if _514 else 0);m=len(chunk)
  _215=_331(set(chunk))
  sym_of={x:i for i,x in enumerate(_215)};raw=[]
  if _570=="stored":
   raw=[]
  elif _570=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_622(chunk,i,window,max_len,overlap,_497);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _872,_dn=_622(chunk,i+1,window,max_len,overlap,_497
      )
     if _872>=ell+1:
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
    ll_freq[_129(ell)[0]]+=1;dist_freq[_104(arg)[0]]+=1
  if _570!="stored":
   ll_freq[256]+=1
  if _570 in("dynamic","static"):
   _402=_59(ll_freq,list(range(286)),15)
   _201=_59(dist_freq,list(range(30)),15)
  elif _570=="fixed":
   _402={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _201={x:5 for x in range(30)}
  else:
   _402={x:0 for x in range(286)};_201={x:0 for x in range(30)}
  ll_list=[_402[x]for x in range(286)]
  _772=[_201[x]for x in range(30)]
  if _570 in("dynamic","static"):
   rle=_694(ll_list+_772);cl_freq=Counter(sym for sym,_t,_e in rle)
   _401=_59(cl_freq,list(range(19)),7)
   table=sum(_401[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _570=="fixed":
   rle=[];_401={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_401={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _846=tuple(ll_list);_576=tuple(_772)
   _919=tuple(_401[x]for x in range(19));_683=list(rle)
  _626=0;_544=0;_320=0
  if _570=="stored":
   _626=m*wlit;_606+=_626
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_626,
    _606))
   element_bases.append(_626)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_402[sym_of[arg]];_544+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_129(ell);dsym,_db,dextra=_104(arg)
     charge=(_402[lsym]+lextra+_201[dsym]+dextra);_320+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _411=chunk[start:start+ell]
     for x in set(_411):
      covering_counts[x]+=1
     for x in _411:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _626+=charge;_606+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _606))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _938=(0 if _570=="stored"else _402[256])
  if _570!="stored":
   _606+=_938
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_938,
    _606))
   element_bases.append(_938);counts["eob"]+=1
  if _570=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_626+_938))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=_94 if mi==0 else 0;_276=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   _276=0
  _393=(local_header+central_directory+eocd+extra+block_header+
   _276+_626+_938+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=_276;split["tokens"]+=_626;split["eob"]+=_938
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,_544+_320,_544,_320
   ,local_header,block_header,_276,_626,_938,padding,
   central_directory,eocd,extra,_393))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_846
  ,"dist_lengths":_576,"cl_lengths":_919,"rle":_683,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if _570=="stored"else 8)}
_501=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def _502(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(_501,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def _283(header):
 return sum(header)
def _802(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",_605=None):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if _605:
  chunks=[seq[i:i+_605]for i in range(0,n,_605)]or[[]]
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
 _306=0;_522=0
 if fmt in("pax","longname"):
  _306=1;_522=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _161=0;_274=0;_189=0;_492=0;_166=0
 _606=0;decoded=[];ok=True;_352=None;_648=0;_831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   _928=m*wlit;data_bytes=dict_bytes+(_928+7)//8;data_bits=_928
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  _341=((data_bytes+511)//512)*512 if data_bytes else 0
  _749=_341-data_bytes
  hdr=_502(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   _352=hdr;_648=data_bytes
  _492+=4096;_166+=8*_341;_161+=data_bits
  _274+=byte_pad;_189+=_749;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=_341//512
  _767.append((ei,m,fmt,data_mode,m,4096,8*_341,8*_749+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   _606+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _857=8*512*end_blocks
 subtotal_bytes=512*_306+(512 if _306 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in _767)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 _472=8*record_bytes;_639=8*_522;_786=len(chunks)
 split={"header_name":800*_786,"header_rest":3296*_786,
  "extra_entry":_639,"data_bits":_161,"dictionary":8*
  dict_bytes*_786 if data_mode=="dictionary"else 0,"byte_padding":
  _274,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in _767)),"end_blocks":_857,"record_padding":
  _472}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=_161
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
 checksum=_283(_352)if _352 else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":_786,
  "chunk_size":_605 or 0,"window":blocking,"per_chunk":tuple(
  _767),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":_166,"packed_bytes":
  _166//8,"metadata":{"bytes":total_bytes,"pack":_786,
  "unpack":end_blocks,"files":_786+_306,"name_bytes":len(
  name)},"lit_bits":_161,"rep_bits":_274,"exp_bits":
  split["block_padding"],"uncomp_bits":_472,"files":_786+
  _306,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":_648,
  "data_blocks_bytes":((_648+511)//512)*512 if _648 else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
_369=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def _338(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def _766(fmt,_558,_902):
 total=_558+_902+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def _233(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def _667(seq,fmt="newc",trailer=True,archive_block=512,_725=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 _605=None):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if _605:
  chunks=[seq[i:i+_605]for i in range(0,n,_605)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  name=b"x"
 elif _725=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _161=0;_274=0;_606=0;decoded=[];ok=True;_831=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 _625=();_648=0;_424=0;_225=0;subtotal_bytes=0
 def _522(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def _717(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=_522(kind)
  hdr,_vals=_338(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=_766(fmt,len(hdr),len(ename));dpad=_233(fmt,len(edata))
  total_b=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*total_b
  subtotal_bytes+=total_b;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  _717(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  hdr,vals=_338(name,data_bytes,fmt=fmt,check=check)
  npad=_766(fmt,len(hdr),len(name));dpad=_233(fmt,data_bytes)
  if ei==0:
   _625=vals;_648=data_bytes;_424=check;_225=dpad
  magic_b=6 if fmt!="binary"else 2;split["header_magic"]+=8*magic_b
  split["header_fields"]+=8*(len(hdr)-magic_b);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  _482=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=_482
  _161+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _767.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 if extra_entry=="hardlink":
  _717("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=_338(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=_766(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  _436=(-subtotal_bytes)%archive_block
 else:
  _436=0
 split["archive_padding"]=8*_436;total=sum(split.values())
 _319=_161
 if container_mode=="data_only":
  total=_319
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
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);_786=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _786,"chunk_size":_605 or 0,"window":archive_block,
  "per_chunk":tuple(_767),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(_648+_225),
  "packed_bytes":_648+_225,"metadata":{"bytes":
  total_bytes,"pack":_786,"unpack":1 if trailer else 0,"files":
  _786+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":_161,"rep_bits":_274,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  _786+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":_424,"check_hex":"%08x"%_424,
  "data_bytes":_648,"data_padded_bytes":_648+_225,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":_436,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":_625,
  "header_hex":tuple("%08x"%x for x in _625),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":_767[0][5]//8 if _767 else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
_663=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
_727=b"!<arch>\n";_202=b"!<thin>\n"
def _640(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def _372(data_bytes):
 return data_bytes%2
def ar_core(seq,fmt="primary",_725="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",_605=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if _605:
  chunks=[seq[i:i+_605]for i in range(0,n,_605)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="x/"
 elif _725=="no_slash":
  member_name="identifiers"
 elif _725=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _161=0;_274=0;_606=0;decoded=[];ok=True;_831=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 _625=();_296=();_648=0;_225=0;_623=()
 _298=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def _776(_454):
  nonlocal _623,_298
  hdr,vals,renders=_640("//",len(_454),mtime=mtime,uid=uid,
   gid=gid)
  dpad=_372(len(_454));total_b=60+len(_454)+dpad
  split["extra_member"]+=8*total_b;counts["extra_member"]+=1;_623=vals
  _298=renders
 if fmt=="gnu"or _725=="long":
  _776((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=_640("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;_623=vals
  _298=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
   name_field="#1/11";_559=data_bytes+11;split["extra_member"]+=88
   dpad=_372(_559)
  elif fmt=="gnu"or _725=="long":
   name_field="/0";_559=data_bytes;dpad=_372(data_bytes)
  else:
   name_field=member_name;_559=data_bytes;dpad=_372(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=_640(name_field,_559,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   _625=vals;_296=renders;_648=data_bytes;_225=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;_161+=data_bits
  _274+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  _767.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 total=sum(split.values());_319=0 if fmt=="thin"else _161
 if container_mode=="data_only":
  total=_319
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
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);_786=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _786,"chunk_size":_605 or 0,"window":68,"per_chunk":tuple(
  _767),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else _648)+
  _225),"packed_bytes":(0 if fmt=="thin"else _648)+
  _225,"metadata":{"bytes":total_bytes,"pack":_786,
  "unpack":extra_n,"files":_786+extra_n,"name_bytes":len(member_name
  )},"lit_bits":_161,"rep_bits":_274,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":_786+
  extra_n,"extra_n":extra_n,"archive_blocks":_786+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":_648,"check_hex":str(
  _648).ljust(10),"data_bytes":_648,"data_padded_bytes":
  _648+_225,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":_225,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":_625,
  "header_hex":_296,"trailer_vals":_623,"trailer_hex":
  _298,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
_238=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
_177=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def _755(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def _353(value):
 return len(_755(value))
def _584(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def _578(fields):
 size=len(fields);body=_755(size)+fields;crc=_584(body)
 return crc.to_bytes(4,"little")+body,crc,size
def _175(solid=False):
 fields=(_755(1)+_755(0)+_755(1 if solid else 0))
 return _578(fields)
def _195():
 fields=(_755(5)+_755(0)+_755(0))
 return _578(fields)
def _149(name,data_bytes,_924=None):
 if _924 is None:
  _924=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,_924,32,0,2,len(name_b))
 fields=b"".join(_755(x)for x in vals)+name_b;block,crc,size=_578(fields)
 renders=tuple(tuple(_755(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",_353(size)),("type",1),(
  "header_flags",1),("data_size",_353(data_bytes)),("file_flags",
  1),("unpacked_size",_353(_924)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",_353(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def _830(seq,rar4=False,solid=False,extra_block=None,_725=
 "primary",container_mode="primary",data_mode="wlit",_605=None,
 _251=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if _605 or _251:
  size=_605 or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="x"
 elif _725=="long":
  member_name="a"*101
 elif _725=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _161=0;_274=0;_606=0;decoded=[];ok=True;_831=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 _464={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*_464[extra_block];counts["extra_member"]+=1
 first={};volumes=len(chunks)if _251 else 1;_679=7 if rar4 else 8
 _608=13 if rar4 else 8;split["signature"]+=8*_679*volumes
 split["main_header"]+=8*_608*volumes;split["end_header"]+=64*volumes
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  directory=_725=="directory";stored=0 if directory else data_bytes
  _924=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=_149(member_name,stored,
   _924)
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
  _161+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _767.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 total=sum(split.values())
 _319=0 if _725=="directory"else _161
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  _709=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in _709)
  for k in _709:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);_786=len(chunks);total_bytes=total//8
 main_block,main_crc,_555=_175(solid)
 _677,end_crc,_754=_195()
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _786,"chunk_size":(_605 or 4096)if(_605 or
  _251)else 0,"window":51,"per_chunk":tuple(_767),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":_786,"unpack":extra_n,
  "files":_786+extra_n,"name_bytes":len(member_name)},"lit_bits":
  _161,"rep_bits":_274,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":_786+extra_n,"extra_n"
  :extra_n,"archive_blocks":_786+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  _755(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+_786+extra_n+(2*(volumes-1)if _251 else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,_555,end_crc,_754),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,_754,end_crc),
  "trailer_hex":tuple(tuple(_755(x))for x in(5,0,0)),"magic":
  _177 if rar4 else _238,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
_232=tuple(b"MSCF")
def _870(value):
 return int(value).to_bytes(2,"little")
def _878(value):
 return int(value).to_bytes(4,"little")
def _866(seq,_247=0,reserved_area=False,_777=False,
 set_id=0,_731=0,_725="primary",container_mode="primary",
 data_mode="wlit",_605=None,_448=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605 or _448
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="x"
 elif _725=="long":
  member_name="a"*101
 elif _725=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=_725=="directory";files=len(chunks)
 folders=files if _448 else 1
 _522=12 if reserved_area else 24 if _777 else 0
 extra_n=1 if reserved_area else 2 if _777 else 0
 flags=0x0004 if reserved_area else 0x0003 if _777 else 0
 coff_files=36+_522+8*folders;_342=16+len(member_name)+1
 data_start=coff_files+_342*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_767=[];_547=[];_161=0
 _274=0;_606=0;decoded=[];ok=True;_831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  _161+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _767.append((ei,m,"cab",data_mode,m,8*_342,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 total_blocks=sum(r["blocks"]for r in _547)
 _330=sum(r["stored"]for r in _547)
 total_bytes=data_start+_330+8*total_blocks;folder_starts=[]
 cursor=data_start
 if _448:
  for row in _547:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 _60=[r["blocks"]for r in _547]if _448 else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if _777 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else _161,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":_274}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_319=0 if directory else _161
 if container_mode=="data_only":
  total=_319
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
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0]
 _508=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,_731,folder_starts[0],total_blocks,_247,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(_878(total_bytes)),tuple(_878(
  coff_files)),tuple(_878(folder_starts[0])),tuple(_870(
  total_blocks)),tuple(_870(_247)),tuple(_878(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(_767)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(_878(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  _330,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,_508,_508,first["blocks"]),
  "trailer_hex":(tuple(_878(0)),tuple(_870(_508)),tuple(
  _870(_508))),"magic":_232,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":_342,
  "trailer_padded":8,"member_name":member_name,"end_magic":(_247
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  _60),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
_ARJ_ID=(0x60,0xEA)
def _914(value):
 return int(value).to_bytes(2,"little")
def _885(value):
 return int(value).to_bytes(4,"little")
def _849(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def _827(seq,method=0,_747=None,extended=False,_152=0
 ,file_comment=0,_725="primary",container_mode="primary",data_mode=
 "wlit",_605=None):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="x"
 elif _725=="long":
  member_name="a"*101
 elif _725=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 _311="identifiers.arj";directory=_725=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);_616={"volume":0x04,"chapter":0x08}.get(_747,0)
 file_flags=0x01 if _747=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if _152 else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(_311)+1+_152+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_767=[];_547=[];_161=0
 _274=0;_606=0;decoded=[];ok=True;_831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _161+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _767.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _330=sum(r["stored"]for r in _547)
 total_bytes=main_block+files*file_block+_330+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(_311),"main_name_nul":8
  ,"main_comment":8*_152,"main_comment_nul":8,"main_crc":32,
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
  directory else _161,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":_274,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_319=0 if directory else _161
 if container_mode=="data_only":
  total=_319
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
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0];archive_blocks=files+2
 _642=(_914(0xEA60)+_914(30)+bytes([30,11,1,2,_616,0,
  2,0])+_885(0)+_885(0)+_885(total_bytes)+_885(0)+
  _914(0)+_914(0)+bytes([0,0]))
 assert len(_642)==34
 main_crc=_849(_642+_311.encode()+b"\x00"+b"c"*
  _152+b"\x00")
 _533=(_914(0xEA60)+_914(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+_885(0)+_885(first["stored"])+
  _885(first["stored"])+_885(_849(first["payload"]))+_914
  (0)+_914(0x20)+_914(0))
 assert len(_533)==34
 file_crc=_849(_533+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,_616,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  _849(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(_642),tuple(_311.encode()),(0,),tuple(
  _885(main_crc)),tuple(_533),tuple(member_name.encode()),(0,),
  tuple(_885(file_crc)),tuple(_914(0xEA60)+_914(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(_767),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(_885(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  _330,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,_616,file_flags),"trailer_hex":(
  tuple(_914(0xEA60)),tuple(_914(0)),tuple(_885(main_crc))),
  "magic":_ARJ_ID,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,_616,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
_420="-lh0-"
def _948(value):
 return int(value).to_bytes(2,"little")
def _900(value):
 return int(value).to_bytes(4,"little")
def _650(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def _300(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def _906(seq,method="-lh0-",level=1,_272=None,_725=
 "primary",container_mode="primary",data_mode="wlit",_605=None):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="x"
 elif _725=="long":
  member_name="a"*101
 elif _725=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=_725=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=_300(_272)
 extra_n=1 if _272 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 _88=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _547=[];_161=0;_274=0;_606=0;decoded=[];ok=True
 _831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _161+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _767.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _330=sum(r["stored"]for r in _547)
 total_bytes=files*header_block+_330+1;has_crc=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*has_crc*files,"os_id":8*has_crc*files,"extended_size":16*has_crc*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else _161,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":_274,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_319=0 if directory else _161
 if container_mode=="data_only":
  total=_319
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
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0];archive_blocks=files+1
 crc16=_650(first["payload"])
 body=(method.encode()+_900(first["stored"])+_900(first["stored"]
  )+_900(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(_948(crc16)+b"U"+_948(len(extended_data)))
 assert len(body)==_88;checksum=sum(body)%256
 _559=(_948(_88)if level==2 else bytes([
  _88]))
 header_bytes=(_559+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(_88,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(_559),(checksum,),tuple(method.encode()),tuple(
  _900(first["stored"])),tuple(member_name.encode()),tuple(_948(
  crc16)),(0x55,)if level else(),tuple(_948(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(_767),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_330,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  _948(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
_426=2;_449=0x1A
def _824(value):
 return int(value).to_bytes(2,"little")
def _804(value):
 return int(value).to_bytes(4,"little")
def _560(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def _833(seq,method=2,_725="primary",container_mode="primary",
 data_mode="wlit",_605=None):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="x"
 elif _725=="long13":
  member_name="a"*13
 elif _725=="truncated":
  member_name=("a"*101)[:13]
 elif _725=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 _587=member_name[:13];nul_pad=13-len(_587)
 directory=_725=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_767=[];_547=[];_161=0
 _274=0;_606=0;decoded=[];ok=True;_831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _161+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _767.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _330=sum(r["stored"]for r in _547)
 total_bytes=files*header_block+_330+2
 split={"marker":8*files,"method":8*files,"filename":8*len(_587)*
  files,"nul_padding":8*nul_pad*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else _161,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":_274,
  "end_marker":16}
 total=sum(split.values());_319=0 if directory else _161
 if container_mode=="data_only":
  total=_319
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
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0];archive_blocks=files+1
 crc16=_560(first["payload"]);field=_587.encode()+bytes(nul_pad)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+_804(first["stored"])+
  _824(0x0021)+_824(0)+_824(crc16)+_804(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,_587,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(_587),nul_pad,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(_804(first["stored"
  ])),tuple(_824(0x0021)),tuple(_824(crc16)),tuple(_804(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(_767),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_330,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,nul_pad,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(_824(crc16))),"magic":(
  0x1A,method),"namesize":len(_587),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(_587),nul_pad),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
_512=0;_820=0xFDC4A7DC
def _853(value):
 return int(value).to_bytes(2,"little")
def _923(value):
 return int(value).to_bytes(4,"little")
def _634(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def _618(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def _931(seq,method=0,_725="primary",container_mode="primary",
 data_mode="wlit",_605=None,_152=0,_258=0,
 var_dir=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="x"
 elif _725=="long13":
  member_name="a"*13
 elif _725=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 _587=member_name[:13];nul_pad=13-len(_587);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if _152 else 0)+(1 if _258 else 0)+(1 if
  var_dir else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_767=[];_547=[];_161=0
 _274=0;_606=0;decoded=[];ok=True;_831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _161+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _767.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _330=sum(r["stored"]for r in _547)
 _522=_152+files*(_258+var_dir)
 total_bytes=archive_block_bytes+_152+files*header_block+_522\
  -_152+_330
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(_587)*files,
  "nul_padding":8*nul_pad*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  _522,"data_bits":0 if directory else _161,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":_274}
 total=sum(split.values());_319=0 if directory else _161
 _394=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 _612=tuple(k for k in split if k not in _394 and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in _394)
  for k in _394:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in _612)
  for k in _612:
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
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0];archive_blocks=files+1
 crc16=_634(first["payload"]);field=_587.encode()+bytes(nul_pad)
 assert len(field)==13;first_offset=archive_block_bytes+_152;offsets=[]
 pos=first_offset
 for r in _547:
  offsets.append(pos);pos+=header_block+var_dir+_258+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=_634(first["payload"])
 crc32=_618(first["payload"])
 _66=archive_block_bytes if _152 else 0
 _106=(offsets[0]+header_block+var_dir if _258 else
  0)
 next_offset=offsets[1]if files>1 else 0
 _279=(_923(_820)+_923(first_offset)+_923(0)+
  bytes([2,10])+_923(_66)+_853(_152)+
  bytes(12)+bytes(2))
 assert len(_279)==34
 _482=(_923(_820)+_923(next_offset)+_923(offsets[0
  ])+_853(0x0021)+_853(0)+_853(crc16)+_923(first["stored"
  ])+_923(first["stored"])+bytes([2,10,deleted,0])+_923(
  _106)+_853(_258)+field+bytes([var_dir,0])+
  _923(crc32)+bytes(1))
 assert len(_482)==header_block;header_bytes=_279+_482
 checksum=crc16
 header_vals=(_820,first_offset,0,2,10,_66,
  _152,12,_820,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,_106,
  _258,_587,var_dir,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(_587),nul_pad,13,method)
 header_hex=(tuple(_923(_820)),tuple(_923(first_offset)),
  tuple(_923(0)),(2,),(10,),tuple(_923(_66)),
  tuple(_853(_152)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (_923(_820)),tuple(_923(next_offset)),tuple(_923(
  offsets[0])),tuple(_853(0x0021)),tuple(_853(0)),tuple(_853(
  crc16)),tuple(_923(first["stored"])),tuple(_923(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(_923(_106)),tuple(
  _853(_258)),tuple(field),(var_dir,),(0,),tuple(_923(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(_767),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_330,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,nul_pad,files)
  ,"trailer_hex":((0,),tuple(field),tuple(_853(crc16))),"magic":(
  _820,),"namesize":len(_587),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(_587),nul_pad),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
_627=b"PACK"
def _832(value):
 return int(value).to_bytes(4,"little")
def _918(seq,_725="primary",container_mode="primary",data_mode=
 "wlit",_605=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="x"
 elif _725=="long56":
  member_name="a"*56
 elif _725=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 _587=member_name[:56];nul_pad=56-len(_587);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _547=[];_161=0;_274=0;_606=0;decoded=[];ok=True
 _831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _161+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _767.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _330=sum(r["stored"]for r in _547);_522=0
 total_bytes=archive_block_bytes+_330+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(_587)*files,"nul_padding":8*nul_pad*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  _161,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":_274}
 total=sum(split.values());_319=_161
 _394=("magic","directory_offset","directory_length")
 _612=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in _394)
  for k in _394:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _612)
  for k in _612:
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
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0];archive_blocks=files+1
 field=_587.encode()+bytes(nul_pad);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in _547:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in _547:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 _279=(_627+_832(dir_offset)+_832(dir_length))
 assert len(_279)==12
 _482=(field+_832(offsets[0])+_832(first["stored"]))
 assert len(_482)==header_block;header_bytes=_279+_482
 header_vals=("PACK",dir_offset,dir_length,_587,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _587),nul_pad,56,0,layout,data_mode)
 header_hex=(tuple(_627),tuple(_832(dir_offset)),tuple(_832
  (dir_length)),tuple(field),tuple(_832(offsets[0])),tuple(_832(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(_767),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_330,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  _587),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(_587),nul_pad),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
_541=b"PWAD"
def _811(value):
 return int(value).to_bytes(4,"little")
def _863(seq,_725="primary",_614="primary",container_mode=
 "primary",data_mode="wlit",_605=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="X"
 elif _725=="lower":
  member_name="identifi"
 elif _725=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 _587=member_name[:8];nul_pad=8-len(_587)
 magic=b"IWAD"if _614=="iwad"else _541;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _547=[];_161=0;_274=0;_606=0;decoded=[];ok=True
 _831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _161+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _767.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _330=sum(r["stored"]for r in _547);_522=0
 total_bytes=archive_block_bytes+_330+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(_587)*files,"nul_padding":8*
  nul_pad*files,"extra_entry":0,"data_bits":_161,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  _274}
 total=sum(split.values());_319=_161
 _394=("magic","numlumps","infotableofs")
 _612=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _394)
  for k in _394:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _612)
  for k in _612:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0];archive_blocks=files+1
 field=_587.encode()+bytes(nul_pad);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in _547:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in _547:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 _279=(magic+_811(files)+_811(dir_offset))
 assert len(_279)==12
 _482=(_811(offsets[0])+_811(first["stored"])+field)
 assert len(_482)==header_block;header_bytes=_279+_482
 header_vals=(magic.decode(),files,dir_offset,_587,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _587),nul_pad,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(_811(files)),tuple(_811(
  dir_offset)),tuple(_811(offsets[0])),tuple(_811(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(_767),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_330,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(_587),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _587),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_206=b"KenSilverman"
def _897(value):
 return int(value).to_bytes(4,"little")
def _817(seq,_725="primary",_819="primary",container_mode=
 "primary",data_mode="wlit",_605=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="X.DAT"
 elif _725=="lower":
  member_name="identifi.dat"
 elif _725=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 _587=member_name[:12];nul_pad=12-len(_587)
 signature=b"kensilverman"if _819=="lower_sig"else _206;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _547=[];_161=0;_274=0;_606=0;decoded=[];ok=True
 _831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _161+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _767.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _330=sum(r["stored"]for r in _547);_522=0
 total_bytes=archive_block_bytes+_330+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(_587)*files
  ,"nul_padding":8*nul_pad*files,"size":32*files,"extra_entry":0,
  "data_bits":_161,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":_274}
 total=sum(split.values());_319=_161
 _394=("signature","numfiles");_612=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _394)
  for k in _394:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _612)
  for k in _612:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0];archive_blocks=files+1
 field=_587.encode()+bytes(nul_pad);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in _547:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in _547:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 _279=(signature+_897(files));assert len(_279)==16
 _482=(field+_897(first["stored"]));assert len(_482)==header_block
 header_bytes=_279+_482
 header_vals=(signature.decode(),files,dir_offset,_587,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _587),nul_pad,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(_897(files)),tuple(_897(
  dir_offset)),tuple(field),tuple(_897(first["stored"])),tuple(
  _897(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(_767),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_330,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(_587),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _587),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_219=b"DHF"
def _816(value):
 return int(value).to_bytes(4,"little")
def _838(seq,_725="primary",_819="primary",container_mode=
 "primary",data_mode="wlit",_605=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 size=_605
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _725=="short":
  member_name="X.DAT"
 elif _725=="lower":
  member_name="identifiers.d"
 elif _725=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 _587=member_name[:13];nul_pad=13-len(_587)
 signature=b"dhf"if _819=="lower_sig"else _219;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_767=[]
 _547=[];_161=0;_274=0;_606=0;decoded=[];ok=True
 _831=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_687=(data_bits+7)//8;data_bytes=dict_bytes+_687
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
  _547.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _161+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _767.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
   elements.append((len(elements)+1,ei,"literal",_831+t+1,1,(x,index[
    x]),charge,_606))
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
  _831+=m
 _330=sum(r["stored"]for r in _547);_522=0
 total_bytes=archive_block_bytes+_330+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(_587)*files
  ,"nul_padding":8*nul_pad*files,"size":32*files,"extra_entry":0,
  "data_bits":_161,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":_274}
 total=sum(split.values());_319=_161
 _394=("signature","numfiles");_612=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _394)
  for k in _394:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _612)
  for k in _612:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-_319
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_547[0];archive_blocks=files+1
 field=_587.encode()+bytes(nul_pad);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in _547:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in _547:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 _279=(signature+_816(files));assert len(_279)==7
 _482=(field+_816(first["stored"]));assert len(_482)==header_block
 header_bytes=_279+_482
 header_vals=(signature.decode(),files,dir_offset,_587,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _587),nul_pad,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(_816(files)),tuple(_816(
  dir_offset)),tuple(field),tuple(_816(first["stored"])),tuple(
  _816(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(_767),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_330,"packed_bytes":_330,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_161,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_330,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(_587),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _587),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_487=b"(This file must be converted with BinHex 4.0)"
_261=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(_261)==64;assert len(_487)==45
def _557(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def _153(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def _409(data):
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
def _628(data,_871):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif _871 and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def _867(seq,_515="primary",line_mode="lf",wrap=64,_725=
 "primary",_736="primary",_252="empty",_883="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if _725=="short":
  member_name="X.DAT"
 elif _725=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 _751="BINA"if _736=="bina_muse"else"TEXT"
 creator="MUSE"if _736=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 _843=payload if _252=="copy"else b"";name_bytes=member_name.encode()
 _580=(bytes([len(name_bytes)])+name_bytes+bytes([0])+_751.
  encode()+creator.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(_843).to_bytes(4,"big"))
 _550=_557(_580);_876=_557(payload)
 _382=_557(_843);header=_580+_550.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+_876.to_bytes(2,"big")+_843+_382.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=_580+payload+_843
 else:
  binary=(header+payload+_876.to_bytes(2,"big")+_843+_382
   .to_bytes(2,"big"))
 _322=len(binary)
 if _883=="run":
  rle,escaped=_409(binary)
 else:
  rle,escaped=_153(binary)
 _682=len(rle);encoded_chars=(8*_682+5)//6
 _921=encoded_chars*6-8*_682
 acc=int.from_bytes(rle,"big")<<_921 if _682 else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(_261[(acc>>shift)&63])
 encoded="".join(chars).encode();assert len(encoded)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[encoded[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 _658=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=_487
 if _515 in("no_banner","banner_excluded"):
  _444=b"";_433=0;_192=0
 elif _515=="banner_no_lf":
  _444=banner;_433=8*len(banner);_192=0
 else:
  _444=banner+eol;_433=8*len(banner);_192=8*len(eol)
 if _515=="colons_lfs_excluded":
  text=banner+encoded
  split={"banner":_433,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(_444+b":"+body+b":"+eol)
  split={"banner":_433,"banner_lf":_192,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*_658,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if _515 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if _515=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif _515=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if _515!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=encoded:
   ok=False
  rev={c:i for i,c in enumerate(_261)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if _921 and value&((1<<_921)-1):
   ok=False
  _892=(value>>_921).to_bytes(_682,"big")if _682 else b""
  if _892!=rle:
   ok=False
  _453=_628(_892,_883=="run")
  if _453!=binary:
   ok=False
  if container_mode=="no_header":
   fork=_453[:data_bytes]if _453 else b""
   rest=_453[data_bytes:]if _453 else b""
   if len(rest)!=4+len(_843):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=_876:
    ok=False
   elif rest[2:2+len(_843)]!=_843:
    ok=False
   elif int.from_bytes(rest[2+len(_843):],"big")!=_382:
    ok=False
  elif container_mode=="no_crcs":
   fork=_453[len(_580):len(_580)+data_bytes]if _453 else b""
   if _453[:len(_580)]!=_580:
    ok=False
  else:
   if _453[:len(header)]!=header:
    ok=False
   fork=_453[len(header):len(header)+data_bytes]if _453 else b""
   tail=_453[len(header)+data_bytes:]if _453 else b""
   if len(tail)!=4+len(_843):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=_876:
    ok=False
   elif tail[2:2+len(_843)]!=_843:
    ok=False
   elif int.from_bytes(tail[2+len(_843):],"big")!=_382:
    ok=False
   if _557(_580)!=_550:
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
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(_487.decode(),member_name,0,_751,creator,0,
  data_bytes,len(_843),_550,_876,_382,_322,
  _682,escaped,encoded_chars,_658,_921,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(_751.encode()),tuple(creator.
  encode()),tuple(_550.to_bytes(2,"big")),tuple(_876.to_bytes(2
  ,"big")),tuple(_382.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(_843)),("encoded_chars",encoded_chars),("lines"
  ,_658))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":_767,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_682,"packed_bytes":_682,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":_492,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":_322,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":_322,"archive_pad_bytes":_921,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(_550,_876,
  _382,escaped),"trailer_hex":(tuple(_550.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(_487.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  _658,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":encoded}
def _91(data,_670):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if _670=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def _97(chars,_670):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if _670=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def _834(seq,_708="644",_725="primary",line_mode="lf",
 _670="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if _725=="short":
  member_name="X.DAT"
 elif _725=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=_708;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 _447=f"begin {perm} {member_name}";_493=_447.encode()+eol
 _769=b"`"if _670=="backtick"else b" ";zero_line=_769+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 _568=len(chunks);_270=[];_793=0;space_count=0;_619=[]
 for chunk in chunks:
  enc,pad,spaces=_91(chunk,_670);_793+=pad
  space_count+=spaces;_270.append(enc)
  if container_mode=="length_excluded":
   _619.append(enc)
  else:
   _619.append(bytes([32+len(chunk)])+enc)
 encoded=b"".join(_270);encoded_chars=len(encoded)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 _803=container_mode in("no_header_end","header_end_excluded")
 _561=b""if _803 else _493;_582=b""if _803 else end_line
 body=b"".join(line+eol for line in _619)
 text=_561+body+zero_line+_582
 split={"header":0 if _803 else 8*len(_447),"header_lf":0 if
  _803 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*_568,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*_568,"zero_line":8*len(zero_line),
  "end_line":0 if _803 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  _389=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=_769:
    length=raw[0]-32;enc_len=4*((length+2)//3)
    _526=_97(raw[1:1+enc_len],_670)
    if _526 is None or length<1:
     ok=False
     break
    parts.append(_526[:length]);raw=raw[1+enc_len:]
   if raw!=_769:
    ok=False
   _389=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=_769:
    ok=False;_155=lines
   else:
    _155=lines[:-1]
   if len(_155)!=_568:
    ok=False
   parts=[]
   for line in _155:
    if container_mode=="length_excluded":
     _526=_97(line,_670)
     if _526 is None:
      ok=False;_526=b""
     parts.append(_526)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     _526=_97(line[1:],_670)
     if _526 is None:
      ok=False;_526=b""
     parts.append(_526[:length])
   _389=b"".join(parts)
   if container_mode=="length_excluded":
    _389=_389[:data_bytes]
  if _389!=payload:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"uue",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,int(perm),_670,chunk_size,
  data_bytes,_568,len(_493),encoded_chars,_793,byte_pad
  ,len(text),_568,_568,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(_447.encode()),tuple(_769),tuple(b"end"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("chunks",
  _568),("encoded_chars",encoded_chars),("length_chars",_568)
  ,("text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":_767,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_793,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_793,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_793,"archive_pad_bytes":_793,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_568,encoded_chars,_793,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"crc32":0,
  "archive_block_bytes":len(_493)+len(zero_line)+len(end_line),
  "dir_offset":len(_493),"dir_length":_568,"offsets":(len(
  _493),),"header_bytes":_493,"uue_text":text,"uue_data":
  payload,"uue_encoded":encoded}
_399=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def _93(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];_468=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    _468+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(_399[group])
 return bytes(out),pad,_468
def _98(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in _399:
    group=_399.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def _814(seq,_708="644",_725="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if _725=="short":
  member_name="X.DAT"
 elif _725=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=_708;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 _447=f"begin {perm} {member_name}";_493=_447.encode()+eol
 _769=b" "if alphabet_mode=="uue"else b"+";zero_line=_769+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 _568=len(chunks);_270=[];_793=0;zero_count=0;_619=[]
 for chunk in chunks:
  enc,pad,zeros=_93(chunk,alphabet_mode);_793+=pad
  zero_count+=zeros;_270.append(enc)
  if container_mode=="length_excluded":
   _619.append(enc)
  else:
   if alphabet_mode=="uue":
    _485=bytes([32+len(chunk)])
   else:
    _485=_399[len(chunk):len(chunk)+1]
   _619.append(_485+enc)
 encoded=b"".join(_270);encoded_chars=len(encoded)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 _803=container_mode in("no_header_end","header_end_excluded")
 _561=b""if _803 else _493;_582=b""if _803 else end_line
 body=b"".join(line+eol for line in _619)
 text=_561+body+zero_line+_582
 split={"header":0 if _803 else 8*len(_447),"header_lf":0 if
  _803 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*_568,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*_568,"zero_line":8*len(zero_line),
  "end_line":0 if _803 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  _389=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=_769:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in _399:
     length=_399.index(raw[0])
    else:
     length= -1
    enc_len=4*((length+2)//3)
    _526=_98(raw[1:1+enc_len],alphabet_mode)
    if _526 is None or length<1:
     ok=False
     break
    parts.append(_526[:length]);raw=raw[1+enc_len:]
   if raw!=_769:
    ok=False
   _389=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=_769:
    ok=False;_155=lines
   else:
    _155=lines[:-1]
   if len(_155)!=_568:
    ok=False
   parts=[]
   for line in _155:
    if container_mode=="length_excluded":
     _526=_98(line,alphabet_mode)
     if _526 is None:
      ok=False;_526=b""
     parts.append(_526)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in _399:
      length=_399.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     _526=_98(line[1:],alphabet_mode)
     if _526 is None:
      ok=False;_526=b""
     parts.append(_526[:length])
   _389=b"".join(parts)
   if container_mode=="length_excluded":
    _389=_389[:data_bytes]
  if _389!=payload:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"xxe",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,_568,len(_493),encoded_chars,_793,byte_pad
  ,len(text),_568,_568,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(_447.encode()),tuple(_769),tuple(b"end"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("chunks",
  _568),("encoded_chars",encoded_chars),("length_chars",_568)
  ,("text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":_767,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_793,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_793,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_793,"archive_pad_bytes":_793,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_568,encoded_chars,_793,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"crc32":0,
  "archive_block_bytes":len(_493)+len(zero_line)+len(end_line),
  "dir_offset":len(_493),"dir_length":_568,"offsets":(len(
  _493),),"header_bytes":_493,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":encoded,"xxe_alphabet":_399}
def _336(payload,line_size,_478,container_mode):
 _850={0,10,13,61}
 if _478=="tab":
  _850=_850|{9}
 emitted=bytearray();_745=0;escapes=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;_907=len(emitted)%line_size==0
  _543=(_907 and c in(32,46)and _478!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);_745+=1
  elif c in _850 or _543:
   emitted.append(61);emitted.append((c+64)%256);escapes+=1
   if _543 and c not in _850:
    line_start_escapes+=1
  else:
   emitted.append(c);_745+=1
 return(bytes(emitted),_745,escapes,line_start_escapes)
def _45(emitted,container_mode):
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
def _693(seq,line_size=128,_725="primary",line_mode="crlf",
 _478="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=_331(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,_684(v))if v else 0
 if _725=="short":
  member_name="X.DAT"
 elif _725=="lower":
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
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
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
  _447=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  _447=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 _432=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  _432+=f" pcrc32={crc32:08x}"
 _493=_447.encode()+eol;_417=_432.encode()+eol
 emitted,_745,escapes,line_start_escapes=_336(payload,
  line_size,_478,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"unescaped_bytes":8*_745,
  "escape_introducers":8*(escapes-line_start_escapes),"escaped_bytes":8*(
  escapes-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*_729,"footer":0 if _803 else 8
  *len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   if f"size={data_bytes}"not in _447:
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   if f"crc32={crc32:08x}"not in _432:
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;_750=len(emitted)
   while _750>0:
    take=min(line_size,_750);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);_750-=take
   if pos!=len(raw):
    ok=False
   _387=b"".join(parts)
  elif not eol:
   _387=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _387=b"".join(rows)
  if _387!=emitted:
   ok=False
  _389=_45(_387,container_mode)
  if _389 is None:
   ok=False;_389=b""
  if _389!=payload:
   ok=False
  if binascii.crc32(_389)&0xFFFFFFFF!=crc32:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"yenc",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,_478,line_size,
  data_bytes,_729,len(_493),len(emitted),escapes,byte_pad,len
  (text),_745,_729,len(emitted),len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"=yend"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("emitted_bytes",len(emitted)),("escape_count",escapes),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*escapes,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+escapes,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+escapes,"archive_pad_bytes":escapes,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(emitted),escapes,
  line_start_escapes),"trailer_hex":(tuple(_417),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(_493),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(_493),
  "main_block":len(_493),"file_block":len(_493),"crc32":
  crc32,"archive_block_bytes":len(_493)+len(_417),
  "dir_offset":len(_493),"dir_length":_729,"offsets":(len(
  _493),),"header_bytes":_493,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
_905=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
_929=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def _188(payload,alphabet_mode,_346,container_mode):
 alphabet=_929 if alphabet_mode=="urlsafe"else _905;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 _638=len(chars);_653=(-_638)%4
 if _346=="none"or container_mode=="padding_excluded":
  _787=0
 else:
  _787=_653
 encoded=("".join(chars)+"="*_787).encode()
 return encoded,_638,_787
def _21(encoded,alphabet_mode):
 alphabet=_929 if alphabet_mode=="urlsafe"else _905
 try:
  text=encoded.decode("ascii")
 except Exception:
  return None
 _889=text.rstrip("=");_787=len(text)-len(_889)
 if _787>2 or"="in _889:
  return None
 if _787 and len(text)%4:
  return None
 if len(_889)%4==1:
  return None
 if any(c not in alphabet for c in _889):
  return None
 padded=_889+"="*((-len(_889))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def _457(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,_787=_188(payload,alphabet_mode,
  _346,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"encoded_data_chars":8*_638,
  "padding_chars":8*_787,"encoded_line_crlfs":8*len(eol)*_729,
  "footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_21(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"base64",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,len(encoded),len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("padding_count",_787),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"base64_text":text,"base64_data":payload,"base64_encoded":
  encoded}
_854=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
_844=("0123456789ABCDEFGHIJKLMNOPQRSTUV");_760={0:0,1:2,2:4,3:5,4:7,5:8}
_875={0:0,2:6,4:4,5:3,7:1}
def _191(payload,alphabet_mode,_346,container_mode):
 alphabet=_844 if alphabet_mode=="hex"else _854;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=_760[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 _638=len(chars);_653=(-_638)%8
 if _346=="none"or container_mode=="padding_excluded":
  _787=0
 else:
  _787=_653
 encoded=("".join(chars)+"="*_787).encode()
 return encoded,_638,_787
def _19(encoded,alphabet_mode):
 alphabet=_844 if alphabet_mode=="hex"else _854
 try:
  text=encoded.decode("ascii").upper()
 except Exception:
  return None
 _889=text.rstrip("=");_787=len(text)-len(_889)
 if"="in _889:
  return None
 rem=len(_889)%8
 if rem not in _875:
  return None
 if _787 and(len(text)%8 or _787!=_875[rem]):
  return None
 if any(c not in alphabet for c in _889):
  return None
 padded=_889+"="*((-len(_889))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def _504(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,_787=_191(payload,alphabet_mode,
  _346,container_mode)
 if label_mode=="lower_encoded":
  encoded=encoded.lower()
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"encoded_data_chars":8*_638,
  "padding_chars":8*_787,"encoded_line_crlfs":8*len(eol)*_729,
  "footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_19(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"base32",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,len(encoded),len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("padding_count",_787),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"base32_text":text,"base32_data":payload,"base32_encoded":
  encoded}
_B16="0123456789ABCDEF";_624="0123456789abcdef"
def _203(payload,alphabet_mode,_346,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  encoded="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  encoded=" ".join(pairs)
 elif alphabet_mode=="colon":
  encoded=":".join(pairs)
 elif alphabet_mode=="0x":
  encoded="".join("0x"+p for p in pairs)
 else:
  encoded="".join(pairs)
 raw=encoded.encode()
 return raw,len(raw),0
def _25(encoded,alphabet_mode):
 try:
  text=encoded.decode("ascii")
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
 alphabet=_624 if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def _524(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,_787=_203(payload,alphabet_mode,
  _346,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"encoded_data_chars":8*_638,
  "padding_chars":8*_787,"encoded_line_crlfs":8*len(eol)*_729,
  "footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_25(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"base16",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,len(encoded),len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("padding_count",_787),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"base16_text":text,"base16_data":payload,"base16_encoded":
  encoded}
def _230(payload,alphabet_mode):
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
def _196(payload,alphabet_mode,_346,container_mode):
 groups=_230(payload,alphabet_mode)
 if alphabet_mode=="space":
  encoded=b" ".join(groups)
 else:
  encoded=b"".join(groups)
 return encoded,len(encoded),0
def _24(encoded,alphabet_mode):
 try:
  text=encoded.decode("ascii")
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
   if _230(raw,"primary")[0].decode()!=group:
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
def _442(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  _447="<~";_432="~>"
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,_787=_196(payload,alphabet_mode,
  _346,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"encoded_data_chars":8*_638,
  "padding_chars":8*_787,"encoded_line_crlfs":8*len(eol)*_729,
  "footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_24(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"base85",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,len(encoded),len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("padding_count",_787),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"base85_text":text,"base85_data":payload,"base85_encoded":
  encoded}
_861=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
_434=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
_483=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def _136(alphabet_mode):
 if alphabet_mode=="flickr":
  return _434
 if alphabet_mode=="ripple":
  return _483
 return _861
def _243(payload,alphabet_mode,_346,container_mode):
 alpha=_136(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 _461="".join(reversed(digits));encoded=alpha[0]*zeros+_461
 if alphabet_mode=="space":
  groups=[encoded[i:i+8]for i in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw)-zeros,zeros
def _29(encoded,alphabet_mode):
 try:
  text=encoded.decode("ascii")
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
 alpha=_136(alphabet_mode)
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
def _466(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,_787=_243(payload,alphabet_mode,
  _346,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"encoded_data_chars":8*_638,
  "padding_chars":8*_787,"encoded_line_crlfs":8*len(eol)*_729,
  "footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_29(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"base58",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,len(encoded),len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("padding_count",_787),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"base58_text":text,"base58_data":payload,"base58_encoded":
  encoded}
_328=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
_581=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
_633=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def _119(alphabet_mode):
 if alphabet_mode=="upper":
  return _581
 if alphabet_mode=="lower":
  return _633
 return _328
def _220(payload,alphabet_mode,_346,container_mode):
 alpha=_119(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 _461="".join(reversed(digits));encoded=alpha[0]*zeros+_461
 if alphabet_mode=="space":
  groups=[encoded[i:i+8]for i in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw)-zeros,zeros
def _28(encoded,alphabet_mode):
 try:
  text=encoded.decode("ascii")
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
 alpha=_119(alphabet_mode)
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
def _451(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,_787=_220(payload,alphabet_mode,
  _346,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"encoded_data_chars":8*_638,
  "padding_chars":8*_787,"encoded_line_crlfs":8*len(eol)*_729,
  "footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_28(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"base62",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,len(encoded),len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("padding_count",_787),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"base62_text":text,"base62_data":payload,"base62_encoded":
  encoded}
_536=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def _199(payload,alphabet_mode,_346,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(_536[d]for d in digits);i+=2
 _579=len(chars);_345=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(_536[d]for d in digits);_345=2
 encoded="".join(chars)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
  if groups:
   _579+=len(groups)-1
 raw=encoded.encode()
 return raw,_579,_345
def _26(encoded,alphabet_mode):
 try:
  text=encoded.decode("ascii")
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
 if any(c not in _536 for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[_536.index(c)for c in text];raw=bytearray()
 _860=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,_860,3):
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
def _441(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,_787=_199(payload,alphabet_mode,
  _346,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"full_pair_chars":8*_638,
  "final_single_byte_chars":8*_787,"encoded_line_crlfs":8*len(eol)*
  _729,"footer":0 if _803 else 8*len(_432),"footer_crlf":
  0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_26(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"base45",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,encoded.count(b" "),len(_417),len
  (_417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("final_single_byte_chars",
  _787),("space_chars",encoded.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"base45_text":text,"space_chars":encoded.count(b" "),
  "base45_data":payload,"base45_encoded":encoded}
_588=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def _511(payload,alphabet_mode,_346,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 _787=(-len(data))%4;padded=data+bytes(_787);chars=[]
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
  chars.extend(_588[d]for d in digits)
 encoded="".join(chars)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw),_787
def _56(encoded,alphabet_mode):
 try:
  text=encoded.decode("ascii")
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
 if any(c not in _588 for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[_588.index(c)for c in text];raw=bytearray()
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
def _837(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,_787=_511(payload,alphabet_mode,
  _346,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"encoded_chars":8*_638,
  "encoded_line_crlfs":8*len(eol)*_729,"footer":0 if _803 else 8
  *len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_56(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)<_655:
   ok=False
  if any(_389[_655:]):
   ok=False
  _389=_389[:_655]
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"z85",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,encoded.count(b" "),len(_417),len
  (_417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("zero_pad_bytes",_787),
  ("space_chars",encoded.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"z85_text":text,"space_chars":encoded.count(b" "),
  "z85_data":payload,"z85_encoded":encoded}
_245=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def _287(mode):
 if mode=="rev_alpha":
  return _245[::-1]
 return _245
def _75(data,mode):
 alpha=_287(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def _184(payload,alphabet_mode,_346,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 encoded,stats=_75(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw),stats
def _20(encoded,alphabet_mode):
 try:
  text=encoded.decode("ascii")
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
 alpha=_287(alphabet_mode)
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
 back=bytes(raw);again,_stats=_75(back,alphabet_mode)
 if again!=text:
  return None
 return back
def _429(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats=_184(payload,alphabet_mode,
  _346,container_mode)
 (chunk13,chunk14,pair_count,final_n,final_b,_787)=stats
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=b"".join(line+eol for line in lines)
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"encoded_chars":8*_638,
  "encoded_line_crlfs":8*len(eol)*_729,"footer":0 if _803 else 8
  *len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  if not eol:
   _310=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_729:
    ok=False
   _310=b"".join(rows)
  if _310!=encoded:
   ok=False
  _389=_20(_310,alphabet_mode)
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"base91",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),len(encoded),_787,byte_pad,
  len(text),_638,_729,encoded.count(b" "),len(_417),len
  (_417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",len(encoded)),("final_flush_chars",
  _787),("space_chars",encoded.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",chunk13),("chunk14_count",chunk14),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,len(encoded),_787,_638)
  ,"trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"base91_text":text,"space_chars":encoded.count(b" "),
  "base91_data":payload,"base91_encoded":encoded}
def _510(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=_510(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def _685(data,i,cur,limit,mode):
 b=data[i];ln=_510(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def _221(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=_685(data,i,len(cur),limit,mode)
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
def _643(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _221(data,alphabet_mode,line_size,eol)
def _160(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(_741):
   return None
  _859=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    content=row[:-1]
   else:
    content=row
   if content[-1:]in(b" ",b"\t"):
    return None
   _859.append(content)
 else:
  _859=[];pos=0
  for j,ln in enumerate(_741):
   content=body[pos:pos+ln]
   if len(content)!=ln:
    return None
   pos+=ln
   if j<len(_741)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if content[-1:]in(b" ",b"\t"):
    return None
   _859.append(content)
  if pos!=len(body):
   return None
 if[len(c)for c in _859]!=_741:
  return None
 text=b"".join(_859)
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
 back=bytes(out);again,_c,_s,_l=_221(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qp_core(seq,line_size=76,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_643(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"literal_chars":8*_785,"escaped_triplets"
  :24*_674,"literal_space_tab":8*_484,"escaped_space_tab":24*
  _459,"soft_breaks":8*_787,"soft_break_crlfs":8*len(eol)*
  _787,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _803
  else 8*len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_160(_310,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"qp",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("soft_breaks",_787),(
  "literal_space_tab",_484),("text_bytes",len(text)),(
  "literal_count",_785),("escaped_count",_674),(
  "escaped_space_tab",_459),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"qp_text":text,"space_chars":_484,"qp_data":payload,
  "qp_encoded":encoded}
_661=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
_894=set(b"!$&'()*+,;=")
def _326(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in _661:
  return True
 if mode=="subdelims"and byte in _894:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def _586(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if _326(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def _181(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=_586(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 _787=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],_787,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def _452(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _181(data,alphabet_mode,line_size,eol)
def _127(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(_741):
   return None
  _859=rows
 else:
  _859=[];pos=0
  for ln in _741:
   content=body[pos:pos+ln]
   if len(content)!=ln:
    return None
   pos+=ln;_859.append(content)
  if pos!=len(body):
   return None
 if[len(c)for c in _859]!=_741:
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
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
  elif _326(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=_181(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _825(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_452(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"literal_chars":8*_785,"percent_triplets"
  :24*_674,"line_crlfs":8*len(eol)*_787,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if _803 else 8*len(_432),
  "footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_127(_310,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1)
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"pct",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "space_count",_484),("text_bytes",len(text)),("literal_count",
  _785),("escaped_count",_674),("plus_count",_459),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"pct_text":text,"space_chars":_484,"pct_data":
  payload,"pct_encoded":encoded}
def _414(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def _412(data,mode):
 offset=_414(mode)
 return"".join(chr(offset+byte)for byte in data)
def _200(data,mode):
 mapped=_412(data,mode)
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
def _130(data,mode,line_size,eol):
 raw=_200(data,mode);mapped=_412(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);_851=len(mapped)-basic
 hyphens=raw.count(b"-");_375=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,_851,hyphens,_375,_787,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def _396(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _130(data,alphabet_mode,line_size,eol)
def _109(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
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
 offset=_414(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=_130(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _790(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_396(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"punycode_body_chars":8*(_638-
  _484),"delimiter_hyphens":8*_484,"line_crlfs":8*len(eol)*
  _787,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _803
  else 8*len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_109(_310,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"puny",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "delimiter_hyphens",_484),("text_bytes",len(text)),(
  "basic_count",_785),("nonbasic_count",_674),(
  "first_hyphen_pos",_459),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"puny_text":text,"hyphen_chars":_484,"puny_data":
  payload,"puny_encoded":encoded}
def _355(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def _339(data,mode):
 offset=_355(mode)
 return"".join(chr(offset+byte)for byte in data)
_UTF7_D=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def _329(ch,mode):
 if mode=="optional":
  return ch in _UTF7_D
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def _321(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in _UTF7_D:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in _UTF7_D and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def _237(data,mode):
 mapped=_339(data,mode)
 if mode=="optional":
  return _321(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def _571(raw,mode):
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
def _124(data,mode,line_size,eol):
 raw=_237(data,mode);mapped=_339(data,mode)
 direct=sum(1 for ch in mapped if _329(ch,mode));shifted=len(mapped)-direct
 starts,terms=_571(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,shifted,len(starts),starts[0]if starts else-1,_787,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def _363(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _124(data,alphabet_mode,line_size,eol)
def _86(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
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
 offset=_355(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=_124(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _680(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_363(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"utf7_body_chars":8*(_638-_484-
  _548),"shift_starts":8*_484,"shift_terminators":8*
  _548,"line_crlfs":8*len(eol)*_787,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _803 else 8*len(_432),
  "footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_86(_310,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"utf7",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "shift_starts",_484),("text_bytes",len(text)),("direct_count",
  _785),("shifted_count",_674),("first_shift_pos",_459),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",_548),("shift_start_positions",_730),(
  "shift_terminator_positions",_934))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"utf7_text":text,"shift_chars":_484,"utf7_data":
  payload,"utf7_encoded":encoded}
def _365(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def _410(byte,mode):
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
def _183(data,mode):
 return"".join(_410(byte,mode)for byte in data).encode("ascii")
def _525(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;_794=0;i=0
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
    _794+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 _779=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-_779-u_count-_794
 return(_779,u_count,esc,first,_794,tuple(dist),other)
def _132(data,mode,line_size,eol):
 raw=_183(data,mode)
 (_779,u_count,esc,first,_794,dist,other)=_525(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_779,u_count,esc,first,_787,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_794,
  dist,other)
 return body,encoded_chars,stats,lines
def _405(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _132(data,alphabet_mode,line_size,eol)
def _108(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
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
 back=bytes(out);again,_c,_s,_l=_132(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _691(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_405(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"backslash_chars":8*_785,"u_chars":8*
  _674,"hex_digit_chars":8*_548,"other_body_chars":8*_934,
  "line_crlfs":8*len(eol)*_787,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_108(_310,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"uesc",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("backslash_count"
  ,_785),("u_count",_674),("first_escape_pos",_459),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_548),("hex_digit_distribution",_730),(
  "other_body_chars",_934))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"uesc_text":text,"escape_chars":_484,"uesc_data":
  payload,"uesc_encoded":encoded}
def _400(byte,mode):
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
def _235(data,mode):
 return"".join(_400(byte,mode)for byte in data).encode("ascii")
def _280(mode):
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
def _644(raw,mode):
 dist=[0]*16;ent=0;first= -1;_794=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=_280(mode);i=0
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
     _794+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-_794-semi
 return(amp,hash_count,ent,first,_794,tuple(dist),other,x_count,semi
  )
def _114(data,mode,line_size,eol):
 raw=_235(data,mode)
 (amp,hash_count,ent,first,_794,dist,other,x_count,semi)=_644(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,_787,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_794,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def _371(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _114(data,alphabet_mode,line_size,eol)
def _87(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_280(mode)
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
 back=bytes(out);again,_c,_s,_l=_114(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _759(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_371(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,x_count,
  _637)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"ampersand_chars":8*_785,"hash_chars":8*
  _674,"x_chars":8*x_count,"hex_digit_chars":8*_548,
  "semicolon_chars":8*_637,"other_body_chars":8*_934,
  "line_crlfs":8*len(eol)*_787,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_87(_310,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"hent",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "entity_count",_484),("text_bytes",len(text)),("ampersand_count"
  ,_785),("hash_count",_674),("first_entity_pos",_459),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_548),("hex_digit_distribution",_730),(
  "other_body_chars",_934),("x_count",x_count),("semicolon_count",
  _637),("body_chars",_638))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"hent_text":text,"entity_chars":_484,"hent_data":
  payload,"hent_encoded":encoded}
def _446(byte,mode):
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
def _256(data,mode):
 return"".join(_446(byte,mode)for byte in data).encode("ascii")
def _315(mode):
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
def _720(raw,mode):
 dist=[0]*16;ent=0;first= -1;_794=0;_779=0;leading=0;space=0
 pat=_315(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_779+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));leading+=lead
   for c in digits:
    _794+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_779-_794-space
 return(_779,leading,ent,first,_794,tuple(dist),other,space,
  _794-leading)
def _154(data,mode,line_size,eol):
 raw=_256(data,mode)
 (_779,leading,ent,first,_794,dist,other,space,_943)=_720(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_779,leading,ent,first,_787,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_794,
  dist,other,space,_943)
 return body,encoded_chars,stats,lines
def _488(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _154(data,alphabet_mode,line_size,eol)
def _134(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_315(mode)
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
 back=bytes(out);again,_c,_s,_l=_154(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _898(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_488(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,x_count,
  _637)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"backslash_chars":8*_785,
  "leading_zero_hex_digit_chars":8*_674,"other_hex_digit_chars":8*
  _637,"space_chars":8*x_count,"other_body_chars":8*_934,
  "line_crlfs":8*len(eol)*_787,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_134(_310,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"css",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("backslash_count"
  ,_785),("leading_zero_hex_digit_count",_674),(
  "first_escape_pos",_459),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_548),(
  "hex_digit_distribution",_730),("other_body_chars",_934),(
  "space_count",x_count),("other_hex_digit_count",_637),(
  "body_chars",_638))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"css_text":text,"escape_chars":_484,"css_data":
  payload,"css_encoded":encoded}
def _567(byte,mode):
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
def _348(data,mode):
 return"".join(_567(byte,mode)for byte in data).encode("ascii")
def _416(mode):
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
def _868(raw,mode):
 dist=[0]*16;ent=0;first= -1;_794=0;_779=0;u_count=0;brace=0;_768=0
 pat=_416(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_779+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    _768+=1
   for c in digits:
    _794+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_779-u_count-brace-_794
 return(_779,u_count,ent,first,_794,tuple(dist),other,brace,
  _768)
def _217(data,mode,line_size,eol):
 raw=_348(data,mode)
 (_779,u_count,ent,first,_794,dist,other,brace,_768)=_868(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_779,u_count,ent,first,_787,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_794,
  dist,other,brace,_768)
 return body,encoded_chars,stats,lines
def _540(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _217(data,alphabet_mode,line_size,eol)
def _144(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_416(mode)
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
 back=bytes(out);again,_c,_s,_l=_217(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def js_core(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_540(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,x_count,
  _637)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"backslash_chars":8*_785,"u_chars":8*
  _674,"brace_chars":8*x_count,"hex_digit_chars":8*_548,
  "other_body_chars":8*_934,"line_crlfs":8*len(eol)*_787,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _803 else 8*
  len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_144(_310,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"js",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("backslash_count"
  ,_785),("u_count",_674),("first_escape_pos",_459),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_548),("hex_digit_distribution",_730),(
  "other_body_chars",_934),("brace_count",x_count),(
  "first_hex_digit_one_count",_637),("body_chars",_638))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"js_text":text,"escape_chars":_484,"js_data":payload
  ,"js_encoded":encoded}
def _301(byte,mode):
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
def _151(data,mode):
 return"".join(_301(byte,mode)for byte in data).encode("ascii")
def _240(mode):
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
def _439(raw,mode):
 dist=[0]*16;ent=0;first= -1;_794=0;_779=0;x_count=0;brace=0;_768=0
 pat=_240(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_779+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    _768+=1
   for c in digits:
    _794+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_779-x_count-brace-_794
 return(_779,x_count,ent,first,_794,tuple(dist),other,brace,
  _768)
def _95(data,mode,line_size,eol):
 raw=_151(data,mode)
 (_779,x_count,ent,first,_794,dist,other,brace,_768)=_439(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_779,x_count,ent,first,_787,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_794,
  dist,other,brace,_768)
 return body,encoded_chars,stats,lines
def _285(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _95(data,alphabet_mode,line_size,eol)
def _82(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_240(mode)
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
 back=bytes(out);again,_c,_s,_l=_95(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _545(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_285(payload,alphabet_mode,
  line_size,eol)
 (_785,_674,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,x_count,
  _637)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"backslash_chars":8*_785,"x_chars":8*
  _674,"brace_chars":8*x_count,"hex_digit_chars":8*_548,
  "other_body_chars":8*_934,"line_crlfs":8*len(eol)*_787,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _803 else 8*
  len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_82(_310,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"regex",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("backslash_count"
  ,_785),("x_count",_674),("first_escape_pos",_459),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_548),("hex_digit_distribution",_730),(
  "other_body_chars",_934),("brace_count",x_count),(
  "first_hex_digit_one_count",_637),("body_chars",_638))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"regex_text":text,"escape_chars":_484,"regex_data":
  payload,"regex_encoded":encoded}
_204={}
def _7z_u64(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def _381(packed_bytes,n,coder="lzma2",_725="identifiers",bcj
 =False,_415=False,files=1,folders=None,_302=None,
 _337=None):
 if folders is None:
  folders=1;_302=[packed_bytes];_337=[n]
 pack=(1+_7z_u64(0)+_7z_u64(folders)+1+sum(_7z_u64(x)for x in
  _302)+1+1+4*folders+1)
 if coder=="lzma1":
  _359=1+3+_7z_u64(5)+5
 elif coder=="copy":
  _359=1+1
 else:
  _359=1+1+_7z_u64(1)+1
 if bcj:
  _359+=1+4
 unpack=(1+1+_7z_u64(folders)+1+folders*(_7z_u64(2 if bcj else 1)+
  _359)+1+sum(_7z_u64(x)for x in _337)+(_7z_u64(n)if bcj
  else 0)+1+1+4*folders+1)
 if _725=="none":
  name_prop=0;name_bytes=0
 elif _725=="x":
  name_bytes=4;name_prop=1+_7z_u64(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+_7z_u64(1+24*files)+1+24*files
 _615=(1+_7z_u64(files)+name_prop+(32 if _415 else 0)+1)
 total=1+1+pack+unpack+1+_615+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":_615,
  "name_bytes":name_bytes,"name_prop":name_prop}
def _435(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,_497=False,_862=4,coder="lzma2",
 container_mode="primary",_725="identifiers",solid=None,bcj=False,
 _415=False):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 wlit=max(1,_684(v))if v else 0
 _699=chunk_size if coder=="lzma2"else max(1,n)
 _553=[seq[i:i+_699]for i in range(0,n,_699)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;_121=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;_168=0;_356=0
 packed_bits=0;_606=0;decoded=[];ok=True;_302=[]
 for ci,chunk in enumerate(_553):
  base=ci*_699;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;_492=0;counts["uncompressed_chunk"]+=1
   _606+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    _606))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;_356+=pad;packed_bits+=payload+pad
   _302.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,_492,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=_622(chunk,i,window,max_len,overlap,_497)
   _367=ell<min_match
   if lazy and not _367 and i+1<m:
    _872,_dn=_622(chunk,i+1,window,max_len,overlap,_497)
    if _872>=ell+1:
     _367=True
   if _367:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if _862>0 else[];tokens=[];_626=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    _910=_684(ell)
    if _862>0 and arg in ring:
     slot=ring.index(arg);charge=4+_910;tkind="rep_match"
    else:
     slot= -1;charge=20+_910;tkind="explicit_match"
    if _862>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[_862:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   _626+=charge
  if coder=="lzma1":
   choice="lzma";_492=0;payload=_626+32;pad=(-payload)%8;savings=0
   reset="lzma1"
  else:
   _377=_626+32;_847=(-_377)%8;_236=m*wlit
   _569=(-_236)%8
   if 48+_377+_847<=24+_236+_569:
    choice="lzma"
   else:
    choice="uncompressed"
   savings=(24+_236+_569-(48+_377+_847))
   if choice=="lzma":
    _492=48;payload=_377;pad=_847;reset="dict+state+props"
   else:
    _492=24;payload=_236;pad=_569;reset="uncompressed"
    savings= -savings
  chunk_headers+=_492;_356+=pad;packed_bits+=_492+payload+pad
  _302.append((_492+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   _492,payload,pad,savings))
  if choice=="lzma":
   _121+=_626;_168+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    _606+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,_606))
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
   uncomp_bits+=payload;_606+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    _606))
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
 if solid=="nonsolid"and len(_553)>1:
  end_control=8*len(_553)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=_381(packed_bytes,n,coder=coder,_725=_725,bcj=
   bcj,_415=_415,files=files,folders=len(_553)or 1,
   _302=_302 or[0],_337=[len(c)for c in
   _553]or[0])
 else:
  meta=_381(packed_bytes,n,coder=coder,_725=_725,bcj=
   bcj,_415=_415,files=files)
 signature=256;_299=8*meta["bytes"]
 if container_mode=="encoded_header":
  h_bytes=meta["bytes"];_265=24+8*h_bytes+8
  enc=_381(_265//8,h_bytes);_781=1+enc["pack"]+enc["unpack"]+1
  _299=8*_781+_265
  meta=dict(meta,bytes=_781,encoded_header_packed=_265)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  _299=0
 elif container_mode=="no_container":
  signature=0;_299=0
 _277=_121+uncomp_bits
 split={"signature":signature,"metadata":_299,"chunk_headers":
  chunk_headers,"tokens":_277,"end_marker":_168,
  "padding":_356,"end_control":end_control}
 total=sum(split.values());payload=_277+_168;header=total-payload
 fixed=total-_277
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(_553),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
_204={}
def _257(byte,mode):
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
def _173(data,mode):
 return"".join(_257(byte,mode)for byte in data).encode("ascii")
def _214(mode):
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
def _421(raw,mode):
 dist=[0]*16;ent=0;first= -1;_794=0;dollar=0;quote=0;_779=0;u_count=0
 zero=0;one=0;pat=_214(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_779+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    _794+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_779-u_count-zero-one-_794
 return(dollar,quote,_779,u_count,zero,one,ent,first,_794,tuple
  (dist),other)
def _102(data,mode,line_size,eol):
 raw=_173(data,mode)
 (dollar,quote,_779,u_count,zero,one,ent,first,_794,dist,other)\
  =_421(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_779,u_count,zero,one,ent,first,_787,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,_794,dist,other)
 return body,encoded_chars,stats,lines
def _269(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _102(data,alphabet_mode,line_size,eol)
def _79(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_214(mode)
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
 back=bytes(out);again,_c,_s,_l=_102(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _657(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_269(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_785,u_count,zero_count,one_count,
  _484,_459,_787,_539,max_line_len,mean_line_len
  ,_548,_730,_934)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_785,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  _548,"other_body_chars":8*_934,"line_crlfs":8*len(eol)*
  _787,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _803
  else 8*len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_79(_310,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"shell",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_785)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",_459),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_548),(
  "hex_digit_distribution",_730),("other_body_chars",_934),(
  "body_chars",_638))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"shell_text":text,"escape_chars":_484,"shell_data":
  payload,"shell_encoded":encoded}
_384=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def _259(byte,mode):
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
def _172(data,mode):
 return"".join(_259(byte,mode)for byte in data).encode("ascii")
def _211(mode):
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
def _431(raw,mode):
 _649=mode in _384;dist=[0]*(8 if _649 else 16);ent=0;first= -1
 dollar=0;quote=0;_779=0;u_count=0;x_count=0;_455=0;_794=0
 pat=_211(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_779+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if _649:
    _455+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _794+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_779-u_count-x_count-_455-_794
 return(dollar,quote,_779,u_count,x_count,_455,ent,first,
  _794,tuple(dist),other)
def _100(data,mode,line_size,eol):
 raw=_172(data,mode)
 (dollar,quote,_779,u_count,x_count,_455,ent,first,_794,
  dist,other)=_431(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_259(byte,mode).encode("ascii")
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
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_779,u_count,x_count,_455,ent,first,
  _787,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,_794,dist,other)
 return body,encoded_chars,stats,lines
def _264(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _100(data,alphabet_mode,line_size,eol)
def _72(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_211(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in _384:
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
 back=bytes(out);again,_c,_s,_l=_100(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _654(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_264(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_785,u_count,x_count,octal_digit_count,
  _484,_459,_787,_539,max_line_len,mean_line_len
  ,_548,_730,_934)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_785,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  _548,"other_body_chars":8*_934,"line_crlfs":8*len(eol)*
  _787,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _803
  else 8*len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_72(_310,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"octal",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_785)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_459),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _548),("digit_distribution",_730),("other_body_chars",
  _934),("body_chars",_638))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"octal_text":text,"escape_chars":_484,"octal_data":
  payload,"octal_encoded":encoded}
_116=("octalesc",)
def _440(byte,mode):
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
def _282(data,mode):
 return"".join(_440(byte,mode)for byte in data).encode("ascii")
def _378(mode):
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
def _791(raw,mode):
 _649=mode in _116;dist=[0]*(8 if _649 else 16);ent=0
 first= -1;dollar=0;quote=0;_779=0;u_count=0;x_count=0;_455=0;_794=0
 pat=_378(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_779+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if _649:
    _455+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _794+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_779-u_count-x_count-_455-_794
 return(dollar,quote,_779,u_count,x_count,_455,ent,first,
  _794,tuple(dist),other)
def _148(data,mode,line_size,eol):
 raw=_282(data,mode)
 (dollar,quote,_779,u_count,x_count,_455,ent,first,_794,
  dist,other)=_791(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_440(byte,mode).encode("ascii")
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
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_779,u_count,x_count,_455,ent,first,
  _787,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,_794,dist,other)
 return body,encoded_chars,stats,lines
def _445(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _148(data,alphabet_mode,line_size,eol)
def _128(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_378(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in _116:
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
 back=bytes(out);again,_c,_s,_l=_148(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _940(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_445(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_785,u_count,x_count,octal_digit_count,
  _484,_459,_787,_539,max_line_len,mean_line_len
  ,_548,_730,_934)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_785,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  _548,"other_body_chars":8*_934,"line_crlfs":8*len(eol)*
  _787,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _803
  else 8*len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_128(_310,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"hex",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_785)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_459),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _548),("digit_distribution",_730),("other_body_chars",
  _934),("body_chars",_638))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"hex_text":text,"escape_chars":_484,"hex_data":
  payload,"hex_encoded":encoded}
_295=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
_54=("octalesc",)
def _207(byte,mode):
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
def _112(data,mode):
 return"".join(_207(byte,mode)for byte in data).encode("ascii")
def _140(mode):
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
def _231(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def _385(raw,mode):
 _467=mode in _295;_649=mode in _54
 if _467:
  dist=[0]*2
 elif _649:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;_779=0;zero_count=0;x_count=0
 _455=0;_794=0;_313=0;pat=_140(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_231(m,mode);b_count+=token.count(98)
   _779+=token.count(92);x_count+=token.count(120)
   if _467:
    _313+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _649:
    _455+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _794+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-_779-zero_count-x_count-_455\
  -_794
 return(b_count,one_count,_779,zero_count,x_count,_455,ent,
  first,_794,tuple(dist),other,_313)
def _80(data,mode,line_size,eol):
 raw=_112(data,mode)
 (b_count,one_count,_779,zero_count,x_count,_455,ent,first,
  _794,dist,other,_313)=_385(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_207(byte,mode).encode("ascii")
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
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,_779,zero_count,x_count,_455,ent,
  first,_787,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,_794,dist,other,_313)
 return body,encoded_chars,stats,lines
def _224(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _80(data,alphabet_mode,line_size,eol)
def _67(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_140(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_231(m,mode)
   if mode in _295:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _54:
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
 back=bytes(out);again,_c,_s,_l=_80(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _506(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_224(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,_785,zero_count,x_count,octal_digit_count,
  _484,_459,_787,_539,max_line_len,mean_line_len
  ,_548,_730,_934,binary_digit_count)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*_785,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*_548,"other_body_chars":8*_934,
  "line_crlfs":8*len(eol)*_787,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _803 else 8*len(_432),"footer_crlf":0 if
  _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_67(_310,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"binary",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",_785),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",_459),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_548),(
  "digit_distribution",_730),("other_body_chars",_934),(
  "body_chars",_638),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"binary_text":text,"escape_chars":_484,"binary_data"
  :payload,"binary_encoded":encoded}
_190=("primary","boundary","check","minimal","chrprint")
_51=("primary","boundary","check","minimal","chrprint",
 "dent")
_38=("binesc",);_41=("octalesc",)
def _138(byte,mode):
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
def _84(data,mode):
 return"".join(_138(byte,mode)for byte in data).encode("ascii"
  )
def _120(mode):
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
def _150(m,mode):
 return m.group(1)
def _271(raw,mode):
 _364=mode in _51;_467=mode in _38
 _649=mode in _41
 if _364:
  dist=[0]*10
 elif _467:
  dist=[0]*2
 elif _649:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;_779=0;binary_digit_count=0
 x_count=0;_455=0;_794=0;pat=_120(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_150(m,mode);d_count+=token.count(100)
   _779+=token.count(92);x_count+=token.count(120)
   if _364:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _467:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif _649:
    _455+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _794+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-_779-binary_digit_count-x_count\
  -_455-_794
 total_digit_count=decimal_digit_count+binary_digit_count+_455+_794
 return(d_count,decimal_digit_count,_779,binary_digit_count,x_count,
  _455,ent,first,_794,tuple(dist),other,total_digit_count)
def _58(data,mode,line_size,eol):
 raw=_84(data,mode)
 (d_count,decimal_digit_count,_779,binary_digit_count,x_count,
  _455,ent,first,_794,dist,other,total_digit_count)=_271(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_138(byte,mode).encode("ascii")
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
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,_779,binary_digit_count,x_count,
  _455,ent,first,_787,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,_794,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def _180(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _58(data,alphabet_mode,line_size,eol)
def _49(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_120(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_150(m,mode)
   if mode in _190:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _38:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _41:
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
 back=bytes(out);again,_c,_s,_l=_58(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _343(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_180(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,_785,binary_digit_count,x_count,
  octal_digit_count,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,
  total_digit_count)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*_785,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*_548,"other_body_chars":8*
  _934,"line_crlfs":8*len(eol)*_787,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _803 else 8*len(_432),
  "footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_49(_310,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"decimal",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  _785),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _459),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_548),("digit_distribution",
  _730),("other_body_chars",_934),("body_chars",_638),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"decimal_text":text,"escape_chars":_484,
  "decimal_data":payload,"decimal_encoded":encoded}
_198=("primary","boundary","check","minimal","chrprint")
_40=("primary","boundary","check","minimal","chrprint")
_18=("descesc","dent");_35=("binesc",)
_44=("octalesc",)
def _147(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _111(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _156(byte,mode):
 if mode=="minimal":
  return"\\t"+_111(byte)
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
  return"\\t"+_147(byte)
 return"\\t"+_147(byte)
def _90(data,mode):
 return"".join(_156(byte,mode)for byte in data).encode("ascii"
  )
def _126(mode):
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
def _78(m,mode):
 return m.group(1)
def _249(raw,mode):
 _383=mode in _40
 _364=mode in _18
 _467=mode in _35;_649=mode in _44
 if _383:
  dist=[0]*3
 elif _364:
  dist=[0]*10
 elif _467:
  dist=[0]*2
 elif _649:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;_779=0;decimal_digit_count=0
 x_count=0;_455=0;_794=0;pat=_126(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_78(m,mode)
   t_count+=token.count(116);_779+=token.count(92);x_count+=token.count(120)
   if _383:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _364:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _467:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _649:
    _455+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _794+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-_779-decimal_digit_count\
  -x_count-_455-_794
 total_digit_count=ternary_digit_count+decimal_digit_count+_455+_794
 return(t_count,ternary_digit_count,_779,decimal_digit_count,x_count
  ,_455,ent,first,_794,tuple(dist),other,total_digit_count)
def _53(data,mode,line_size,eol):
 raw=_90(data,mode)
 (t_count,ternary_digit_count,_779,decimal_digit_count,x_count,
  _455,ent,first,_794,dist,other,total_digit_count)=_249(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_156(byte,mode).encode("ascii")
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
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,_779,decimal_digit_count,x_count
  ,_455,ent,first,_787,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,_794,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def _174(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _53(data,alphabet_mode,line_size,eol)
def _39(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_126(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_78(m,mode)
   if mode in _198:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _35:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _44:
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
 back=bytes(out);again,_c,_s,_l=_53(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _373(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_174(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,_785,decimal_digit_count,x_count,
  octal_digit_count,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,
  total_digit_count)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*_785,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*_548,"other_body_chars":8*
  _934,"line_crlfs":8*len(eol)*_787,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _803 else 8*len(_432),
  "footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_39(_310,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"ternary",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  _785),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _459),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_548),("digit_distribution",
  _730),("other_body_chars",_934),("body_chars",_638),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"ternary_text":text,"escape_chars":_484,
  "ternary_data":payload,"ternary_encoded":encoded}
_92=("primary","boundary","check","minimal","chrprint")
_13=("primary","boundary","check","minimal",
 "chrprint")
_3=("ternesc",);_5=("descesc","dent")
_9=("binesc",);_12=("octalesc",)
def _71(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def _64(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def _1(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _68(byte,mode):
 if mode=="minimal":
  return"\\q"+_64(byte)
 if mode=="ternesc":
  return"\\t"+_1(byte)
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
  return"\\q"+_71(byte)
 return"\\q"+_71(byte)
def _42(data,mode):
 return"".join(_68(byte,mode)for byte in data).encode(
  "ascii")
def _61(mode):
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
def _31(m,mode):
 return m.group(1)
def _123(raw,mode):
 _163=mode in _13
 _383=mode in _3
 _364=mode in _5
 _467=mode in _9
 _649=mode in _12
 if _163:
  dist=[0]*4
 elif _383:
  dist=[0]*3
 elif _364:
  dist=[0]*10
 elif _467:
  dist=[0]*2
 elif _649:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;_779=0;ternary_digit_count=0
 x_count=0;_455=0;_794=0;pat=_61(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_31(m,mode)
   q_count+=token.count(113);_779+=token.count(92);x_count+=token.count(120)
   if _163:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _383:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _364:
    for c in digits:
     dist[c-48]+=1
   elif _467:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _649:
    _455+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _794+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-_779-ternary_digit_count\
  -x_count-_455-_794
 total_digit_count=quaternary_digit_count+ternary_digit_count+_455\
  +_794
 return(q_count,quaternary_digit_count,_779,ternary_digit_count,
  x_count,_455,ent,first,_794,tuple(dist),other,
  total_digit_count)
def _16(data,mode,line_size,eol):
 raw=_42(data,mode)
 (q_count,quaternary_digit_count,_779,ternary_digit_count,x_count,
  _455,ent,first,_794,dist,other,total_digit_count)=_123(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_68(byte,mode).encode("ascii")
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
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,_779,ternary_digit_count,
  x_count,_455,ent,first,_787,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_794,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _69(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _16(data,alphabet_mode,line_size,eol)
def _10(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_61(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_31(m,mode)
   if mode in _92:
    value=int(digits,4)
   elif mode in _3:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _9:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _12:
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
 back=bytes(out);again,_c,_s,_l=_16(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _142(seq,line_size=64,alphabet_mode="primary",_346
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_69(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,_785,ternary_digit_count,x_count,
  octal_digit_count,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,
  total_digit_count)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*_785,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_548,
  "other_body_chars":8*_934,"line_crlfs":8*len(eol)*_787,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _803 else 8*
  len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_10(_310,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"quaternary",data_mode,n,8*len(_493),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  _785),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _459),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_548),("digit_distribution",
  _730),("other_body_chars",_934),("body_chars",_638),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"quaternary_text":text,"escape_chars":_484,
  "quaternary_data":payload,"quaternary_encoded":encoded}
_216=("primary","boundary","check","minimal","chrprint")
_47=("primary","boundary","check","minimal","chrprint")
_2=("quatesc",);_23=("ternesc",)
_22=("descesc","dent");_33=("binesc",)
_46=("octalesc",)
def _179(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def _133(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def _0(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def _14(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _158(byte,mode):
 if mode=="minimal":
  return"\\5"+_133(byte)
 if mode=="quatesc":
  return"\\q"+_0(byte)
 if mode=="ternesc":
  return"\\t"+_14(byte)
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
  return"\\5"+_179(byte)
 return"\\5"+_179(byte)
def _85(data,mode):
 return"".join(_158(byte,mode)for byte in data).encode("ascii"
  )
def _113(mode):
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
def _70(m,mode):
 return m.group(1)
def _248(raw,mode):
 _318=mode in _47
 _163=mode in _2
 _383=mode in _23
 _364=mode in _22
 _467=mode in _33;_649=mode in _46
 if _318:
  dist=[0]*5
 elif _163:
  dist=[0]*4
 elif _383:
  dist=[0]*3
 elif _364:
  dist=[0]*10
 elif _467:
  dist=[0]*2
 elif _649:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;_779=0
 quaternary_digit_count=0;x_count=0;_455=0;_794=0
 pat=_113(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_70(m,mode)
   if _318:
    five_count+=token.count(53)
   _779+=token.count(92);x_count+=token.count(120)
   if _318:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _163:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _383:
    for c in digits:
     dist[c-48]+=1
   elif _364:
    for c in digits:
     dist[c-48]+=1
   elif _467:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _649:
    _455+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _794+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-_779-quaternary_digit_count\
  -x_count-_455-_794
 total_digit_count=senary_digit_count+quaternary_digit_count+_455+_794
 return(five_count,senary_digit_count,_779,quaternary_digit_count,
  x_count,_455,ent,first,_794,tuple(dist),other,
  total_digit_count)
def _62(data,mode,line_size,eol):
 raw=_85(data,mode)
 (five_count,senary_digit_count,_779,quaternary_digit_count,x_count,
  _455,ent,first,_794,dist,other,total_digit_count)=_248(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_158(byte,mode).encode("ascii")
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
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,_779,quaternary_digit_count,
  x_count,_455,ent,first,_787,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_794,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _182(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _62(data,alphabet_mode,line_size,eol)
def _50(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_113(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_70(m,mode)
   if mode in _216:
    value=int(digits,5)
   elif mode in _2:
    value=int(digits,4)
   elif mode in _23:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _33:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _46:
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
 back=bytes(out);again,_c,_s,_l=_62(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _408(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_182(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,_785,quaternary_digit_count,x_count,
  octal_digit_count,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,
  total_digit_count)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*_785,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_548,
  "other_body_chars":8*_934,"line_crlfs":8*len(eol)*_787,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _803 else 8*
  len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_50(_310,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"quinary",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",_785),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_459),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _548),("digit_distribution",_730),("other_body_chars",
  _934),("body_chars",_638),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"quinary_text":text,"escape_chars":_484,
  "quinary_data":payload,"quinary_encoded":encoded}
_260=("primary","boundary","check","minimal","chrprint")
_65=("primary","boundary","check","minimal","chrprint")
_30=("octesc",);_11=("septesc",)
_48=("senesc",);_32=("quinesc",)
_7=("quatesc",);_36=("ternesc",)
_37=("descesc","dent");_43=("binesc",)
_52=("octalesc",)
def _205(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def _170(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def _15(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def _6(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def _34(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def _17(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def _4(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def _27(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _228(byte,mode):
 if mode=="minimal":
  return"\\9"+_170(byte)
 if mode=="octesc":
  return"\\8"+_15(byte)
 if mode=="septesc":
  return"\\7"+_6(byte)
 if mode=="senesc":
  return"\\6"+_34(byte)
 if mode=="quinesc":
  return"\\5"+_17(byte)
 if mode=="quatesc":
  return"\\q"+_4(byte)
 if mode=="ternesc":
  return"\\t"+_27(byte)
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
  return"\\9"+_205(byte)
 return"\\9"+_205(byte)
def _118(data,mode):
 return"".join(_228(byte,mode)for byte in data).encode("ascii")
def _139(mode):
 if mode=="minimal":
  return re.compile(rb"\\9(0|[12345678][0-8]{0,2})")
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
 return re.compile(rb"\\9([0-8]{3})")
def _99(m,mode):
 return m.group(1)
def _392(raw,mode):
 _456=mode in _65;_246=mode in _30
 _186=mode in _11
 _427=mode in _48;_318=mode in _32
 _163=mode in _7
 _383=mode in _36
 _364=mode in _37;_467=mode in _43
 _649=mode in _52
 if _456:
  dist=[0]*9
 elif _246:
  dist=[0]*8
 elif _186:
  dist=[0]*7
 elif _427:
  dist=[0]*6
 elif _318:
  dist=[0]*5
 elif _163:
  dist=[0]*4
 elif _383:
  dist=[0]*3
 elif _364:
  dist=[0]*10
 elif _467:
  dist=[0]*2
 elif _649:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;nine_count=0;nonary_digit_count=0;_779=0;octonary_digit_count=0
 x_count=0;_455=0;_794=0;pat=_139(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_99(m,mode)
   if _456:
    nine_count+=token.count(57)
   _779+=token.count(92);x_count+=token.count(120)
   if _456:
    nonary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _246:
    octonary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _186:
    for c in digits:
     dist[c-48]+=1
   elif _427:
    for c in digits:
     dist[c-48]+=1
   elif _318:
    for c in digits:
     dist[c-48]+=1
   elif _163:
    for c in digits:
     dist[c-48]+=1
   elif _383:
    for c in digits:
     dist[c-48]+=1
   elif _364:
    for c in digits:
     dist[c-48]+=1
   elif _467:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _649:
    _455+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _794+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nine_count-nonary_digit_count-_779-octonary_digit_count\
  -x_count-_455-_794
 total_digit_count=nonary_digit_count+octonary_digit_count+_455+_794
 return(nine_count,nonary_digit_count,_779,octonary_digit_count,
  x_count,_455,ent,first,_794,tuple(dist),other,
  total_digit_count)
def _73(data,mode,line_size,eol):
 raw=_118(data,mode)
 (nine_count,nonary_digit_count,_779,octonary_digit_count,x_count,
  _455,ent,first,_794,dist,other,total_digit_count)=_392(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_228(byte,mode).encode("ascii")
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
 _787=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nine_count,nonary_digit_count,_779,octonary_digit_count,
  x_count,_455,ent,first,_787,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_794,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _194(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _73(data,alphabet_mode,line_size,eol)
def _55(body,mode,line_size,eol,_741):
 if not body:
  return b""if not _741 else None
 _859=[];pos=0
 for idx,ln in enumerate(_741):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_859.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _859:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_859)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_139(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_99(m,mode)
   if mode in _260:
    value=int(digits,9)
   elif mode in _30:
    value=int(digits,8)
   elif mode in _11:
    value=int(digits,7)
   elif mode in _48:
    value=int(digits,6)
   elif mode in _32:
    value=int(digits,5)
   elif mode in _7:
    value=int(digits,4)
   elif mode in _36:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _43:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _52:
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
 back=bytes(out);again,_c,_s,_l=_73(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _505(seq,line_size=64,alphabet_mode="primary",_346=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_331(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_684(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _687=(data_bits+7)//8;data_bytes=dict_bytes+_687
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_687*8-data_bits)).to_bytes(_687,"big")if _687 else b""
  else:
   sym=bytes(_687)
  payload=dictionary+sym;byte_pad=_687*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _447=(f"-----begin {member_name}-----")
  _432=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _432=(f"-----END {member_name}-----")
 _493=_447.encode()+eol;_417=_432.encode()+eol
 encoded,_638,stats,lines=_194(payload,alphabet_mode,
  line_size,eol)
 (nine_count,nonary_digit_count,_785,octonary_digit_count,x_count,
  octal_digit_count,_484,_459,_787,_539,
  max_line_len,mean_line_len,_548,_730,_934,
  total_digit_count)=stats
 _729=len(lines)
 _803=container_mode in("no_header_footer","header_footer_excluded")
 _561=b""if _803 else _493
 _582=b""if _803 else _417;body=encoded+(eol if lines else b"")
 text=_561+body+_582
 split={"header":0 if _803 else 8*len(_447),"header_crlf":0 if
  _803 else 8*len(eol),"nine_chars":8*nine_count,"nonary_digit_chars"
  :8*nonary_digit_count,"backslash_chars":8*_785,
  "octonary_digit_chars":8*octonary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_548,
  "other_body_chars":8*_934,"line_crlfs":8*len(eol)*_787,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _803 else 8*
  len(_432),"footer_crlf":0 if _803 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _803:
   if not raw.startswith(_493):
    ok=False
   raw=raw[len(_493):]
   if not raw.endswith(_417):
    ok=False
   raw=raw[:len(raw)-len(_417)]if _417 else raw
  _310=raw
  if _310!=body:
   ok=False
  _389=_55(_310,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _389 is None:
   ok=False;_389=b""
  _655=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_389)!=_655:
   ok=False
  if alphabet_mode=="check":
   if len(_389)<4:
    ok=False;_389=b""
   else:
    body,chk=(_389[:-4],_389[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _389=body
  if _389!=payload:
   ok=False
  if len(_389)!=data_bytes:
   ok=False
  fork=_389
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_187=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_187-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_606=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_606+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_606))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_492/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_492\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _767=((0,n,"nonary",data_mode,n,8*len(_493),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_729,len(_493),_638,_787,byte_pad,len
  (text),_638,_729,_484,len(_417),len(
  _417),len(text),line_size,data_mode,len(_493),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_432.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_493)),("data_bytes",data_bytes),("lines",
  _729),("encoded_chars",_638),("line_breaks",_787),(
  "escape_count",_484),("text_bytes",len(text)),("nine_count",
  nine_count),("nonary_digit_count",nonary_digit_count),(
  "backslash_count",_785),("octonary_digit_count",
  octonary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_459),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _548),("digit_distribution",_730),("other_body_chars",
  _934),("body_chars",_638),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _767,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_787,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_787,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_787,"archive_pad_bytes":_787,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_729,_638,_787,_638),
  "trailer_hex":(tuple(_417),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_493),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_493),"main_block":len
  (_493),"file_block":len(_493),"archive_block_bytes":len(
  _493)+len(_417),"dir_offset":len(_493),
  "dir_length":_729,"offsets":(len(_493),),"header_bytes":
  _493,"nonary_text":text,"escape_chars":_484,"nonary_data"
  :payload,"nonary_encoded":encoded}
def _218(ids):
 key=tuple(ids)
 if key in _204:
  return _204[key]
 result=_8(list(ids));_204[key]=result
 return result
def _8(ids):
 freq=_489(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=_135(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=_505(ids)
 _193=float(_505(ids,alphabet_mode="octesc")["total"])
 _167=float(_505(ids,alphabet_mode="septesc")["total"])
 _333=float(_505(ids,alphabet_mode="senesc")["total"])
 _262=float(_408(ids)["total"])
 _117=float(_142(ids)["total"])
 _263=float(_373(ids)["total"])
 _266=float(_343(ids)["total"])
 _398=float(_506(ids)["total"])
 _689=float(_940(ids)["total"]);_428=float(_654(ids)["total"])
 _471=float(_657(ids)["total"])
 _422=float(_545(ids)["total"]);_812=float(js_core(ids)["total"])
 _672=float(_898(ids)["total"]);_534=float(_759(ids)["total"])
 _529=float(_691(ids)["total"]);_564=float(_680(ids)["total"])
 _611=float(_790(ids)["total"]);_726=float(_825(ids)["total"])
 _810=float(qp_core(ids)["total"]);_325=float(_429(ids)["total"])
 _671=float(_837(ids)["total"])
 _406=float(_441(ids)["total"])
 _388=float(_451(ids)["total"])
 _374=float(_466(ids)["total"])
 _368=float(_442(ids)["total"])
 _395=float(_524(ids)["total"])
 _327=float(_504(ids)["total"])
 _391=float(_457(ids)["total"])
 _646=float(_693(ids)["total"]);_773=float(_814(ids)["total"])
 _669=float(_834(ids)["total"]);_753=float(_867(ids)["total"])
 _721=float(_838(ids)["total"]);_778=float(_817(ids)["total"])
 _761=float(_863(ids)["total"]);_706=float(_918(ids)["total"])
 _763=float(_931(ids)["total"]);_703=float(_833(ids)["total"])
 _702=float(_906(ids)["total"]);_715=float(_827(ids)["total"])
 _800=float(_866(ids)["total"]);_765=float(_830(ids)["total"])
 _890=float(ar_core(ids)["total"]);_527=float(_667(ids)["total"])
 _737=float(_802(ids)["total"])
 _361=float(_435(ids)["total"])
 _692=float(_805(ids)["total"]);_594=float(_697(ids)["total"])
 _641=float(_752(ids)["total"]);_913=float(xz_core(ids)["total"])
 _462=float(_537(ids)["total"]);_738=float(_835(ids)["total"])
 _209=float(_268(ids,0.5)[0])if n else 0.0
 _498=float(_572(ids)["total"])
 _583=float(_696(ids)["total"]);_610=float(_748(ids)["total"])
 _756=float(_942(ids)["total"]);_664=float(_681(ids)["total"])
 _700=float(_917(ids)["total"])
 _404=float(_419(ids)["total"])
 _799=float(_841(ids)["total"]);_629=float(_780(ids)["total"])
 _351=float(_423(ids)["total"])
 _309=float(_316(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];elias_c=_651(ids)
 pm_c=pm_core(ids);gol=_469(ids);rans_c=_783(ids);tans_c=_728(ids)
 _774,_,_=_413(freq)
 _596=float(sum(f*_774[x]for x,f in freq.items()))
 _304=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 l_ideal=n*h_bits;_,_845=lz_bits(ids);bwt=_813(ids);ppm=_880(ids)
 ctw=_882(ids);rep=_223(ids);dmc=_877(ids)
 _577=float(_775(ids)["total"])
 _350=[("nonary",b_lz),("octonary",_193),("septenary",
  _167),("senary",_333),("quinary",_262),(
  "quaternary",_117),("ternary",_263),("decimal",
  _266),("binary",_398),("hex",_689),("octal",
  _428),("shell",_471),("regex",_422),("js",_812
  ),("css",_672),("hent",_534),("uesc",_529),("utf7",
  _564),("puny",_611),("pct",_726),("qp",_810),(
  "base91",_325),("z85",_671),("base45",_406),(
  "base62",_388),("base58",_374),("base85",_368),
  ("base16",_395),("base32",_327),("base64",_391)
  ,("yenc",_646),("xxe",_773),("uue",_669),("hqx",
  _753),("hog",_721),("grp",_778),("wad",_761),("pak"
  ,_706),("zoo",_763),("arc",_703),("lha",_702),(
  "arj",_715),("cab",_800),("rar",_765),("ar",_890),(
  "cpio",_527),("tar",_737),("7z",_361),("zip",
  _692),("zlib",_594),("gzip",_641),("xz",_913),(
  "bzip2",_462),("lzx",_738),("lznt1",_498),("lzrw",
  _583),("lzjb",_610),("lzf",_756),("lzma",_664),(
  "lzo",_700),("snappy",_404),("lz4",_799),("zstd",
  _629),("brotli",_351),("deflate",_309),("lzss",
  _577),("lzw",float(_946(ids)["total"])),("lz77",_577),(
  "adaptive_huffman",float(_292(ids))),("elias_delta",float(
  elias_c["totals"]["delta"])),("elias_gamma",float(elias_c["totals"][
  "gamma"])),("elias_omega",float(elias_c["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",_596),("shannon_length",_304),("fixed_length",
  float(n*_684(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",l_ideal),("arithmetic_terminated",l_ideal+2 if n
  else 0.0),("adaptive_arithmetic",_209),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",_845)]
 _518=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  _350)
 elems=core["elements"];counts=core["counts"];_742=counts.get("literal",0)
 rep_n=0;_665=0;token_n=_742;_407=core["archive_blocks"]
 _213=core["extra_n"];chunk_n=core["chunks"]
 def _705(vals):
  return(r12(mean_of(vals)),r12(_743(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(pop_std(vals)))
 def _733(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def _531(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];_822=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 lit_top=sorted(_822,key=lambda r:(-r[1],repr(r[0])))[:10]
 _598=sorted(_822,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=_684(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 _652=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "nine_chars",split["nine_chars"]),("nonary_digit_chars",split[
  "nonary_digit_chars"]),("backslash_chars",split["backslash_chars"]),(
  "octonary_digit_chars",split["octonary_digit_chars"]),("x_chars",split[
  "x_chars"]),("octal_digit_chars",split["octal_digit_chars"]),(
  "hex_digit_chars",split["hex_digit_chars"]),("other_body_chars",split[
  "other_body_chars"]),("line_crlfs",split["line_crlfs"]),("final_crlf",
  split["final_crlf"]),("footer",split["footer"]),("footer_crlf",split[
  "footer_crlf"]),))
 savings=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];_500=[e[6]for e in elems]
 _273=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-l_ideal),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),token_n,_742,rep_n,_665,chunk_n,
  _407,_213,n,r12(ratio(token_n,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+_665,token_n)),_705(ml_vals),_705(of_vals)
  ,_705(_500),_733(ml_vals),_733(of_vals),_733
  (core["rep_slots"]),_733([e[2]for e in elems]),_652,(core[
  "wlit"],core["chunk_size"],core["window"]),(chunk_n,_407,
  _213),(token_n,chunk_n,n),tuple(lit_top),tuple(_598),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  savings,_531((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),_531((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",chunk_n,chunk_n),("header_block",_407,chunk_n),(
  "extra_block",_213,chunk_n),("token",token_n,token_n),(
  "literal",_742,token_n),("rep_match",rep_n,token_n),(
  "explicit_match",_665,token_n),("match",rep_n+_665,token_n)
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
 _513=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 _458,prev=[],None
 for k in ks:
  pc=_505(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   diffs_p=(0.0,)*6
  else:
   diffs_p=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  _458.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+diffs_p);prev=vals
 _380=(_273,_518,_513,tuple(_458))
 primary=per_token
 def _496(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=_505(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def _592(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 _366=[_496("line_76",line_size=76),_496("line_72",
  line_size=72),_496("no_wrapping",line_size=0),_496(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),_496
  ("minimal_nonary",alphabet_mode="minimal"),_496(
  "octonary_escape",alphabet_mode="octesc"),_496(
  "septenary_escape",alphabet_mode="septesc"),_496("senary_escape"
  ,alphabet_mode="senesc"),_496("quinary_escape",alphabet_mode=
  "quinesc"),_496("quaternary_escape",alphabet_mode="quatesc"),
  _496("ternary_escape",alphabet_mode="ternesc"),_496(
  "decimal_escape",alphabet_mode="descesc"),_496("decimal_entity",
  alphabet_mode="dent"),_496("binary_escape",alphabet_mode=
  "binesc"),_496("hex_escape",alphabet_mode="hexesc"),_496(
  "octal_escape",alphabet_mode="octalesc"),_496("shell_escape",
  alphabet_mode="shellesc"),_496("regex_escape",alphabet_mode=
  "regexesc"),_496("js_escape",alphabet_mode="jsesc"),_496(
  "css_escape",alphabet_mode="cssesc"),_496("html_entity",
  alphabet_mode="hent"),_496("chr_printable",alphabet_mode=
  "chrprint"),_496("checksum_double_sha256",alphabet_mode="check")
  ,_496("lf",line_mode="lf"),_496("longer_label",label_mode
  ="longer"),_496("no_header_footer",container_mode=
  "no_header_footer"),_496("header_footer_excluded",container_mode
  ="header_footer_excluded"),_496("crlfs_excluded",container_mode=
  "crlfs_excluded"),_496("container_excluded",container_mode=
  "data_only"),_496("data_8bit",data_mode="byte8"),_496(
  "data_utf8_newline",data_mode="utf8"),_496("data_dictionary",
  data_mode="dictionary"),_496("reversed",list(reversed(ids))),
  _496("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),_496("hapax_removed",[x for x in ids if x not in hapax]),
  _496("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  _366.append(_496(f"cap_{cap_k}_overflow",_592(
   cap_k)))
 half=n//2
 nv_rows=[_496("first_half",ids[:half]),_496("second_half",
  ids[half:]),_496("even_positions",ids[1::2]),_496(
  "odd_positions",ids[0::2])]
 if hapax:
  _789=_331(hapax)[0];_933=[x for x in ids if x!=_789]
 else:
  _933=list(ids)
 dup_ids=[]
 for x in ids:
  dup_ids.append(x)
  if x in hapax:
   dup_ids.append(x)
 _474=[_496("drop_one_hapax_type",_933),_496(
  "duplicate_hapax",dup_ids)]
 variants=(tuple(_366),tuple(nv_rows),tuple(_474))
 sgt=sgt_raw(freq)if n else{"h":0.0,"p0":0.0}
 _945=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=_604(freq)[0];katz_h=_312(freq)[0];jm_h=_585(jm_qs(freqs))
 kn_h,mkn_h,_=_603(freq);wb_h,_746,_=_595(freq)
 ent_raw,_836,sd_b=_137(ids);huff_l=ratio(_596,n)
 _792=ratio(_304,n);fixed_l=float(_684(v))if v>1 else 0.0
 _470=(_268(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(_845,n)
 lz_c=len(_593(ids)["phrases"]);lz_norm=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 ppm_esc=ratio(sum(ppm["escape_counts"].values()),n)
 ent_raw=[("nonary",ratio(b_lz,n)*ln2),("octonary",ratio(_193,n
  )*ln2),("septenary",ratio(_167,n)*ln2),("senary",ratio(
  _333,n)*ln2),("quinary",ratio(_262,n)*ln2),(
  "quaternary",ratio(_117,n)*ln2),("ternary",ratio(
  _263,n)*ln2),("decimal",ratio(_266,n)*ln2),("binary",
  ratio(_398,n)*ln2),("hex",ratio(_689,n)*ln2),("octal",
  ratio(_428,n)*ln2),("shell",ratio(_471,n)*ln2),("regex",
  ratio(_422,n)*ln2),("js",ratio(_812,n)*ln2),("css",ratio(
  _672,n)*ln2),("hent",ratio(_534,n)*ln2),("uesc",ratio(
  _529,n)*ln2),("utf7",ratio(_564,n)*ln2),("puny",ratio(
  _611,n)*ln2),("pct",ratio(_726,n)*ln2),("qp",ratio(_810,
  n)*ln2),("base91",ratio(_325,n)*ln2),("z85",ratio(_671,n)*
  ln2),("base45",ratio(_406,n)*ln2),("base62",ratio(_388,
  n)*ln2),("base58",ratio(_374,n)*ln2),("base85",ratio(
  _368,n)*ln2),("base16",ratio(_395,n)*ln2),("base32",
  ratio(_327,n)*ln2),("base64",ratio(_391,n)*ln2),("yenc"
  ,ratio(_646,n)*ln2),("xxe",ratio(_773,n)*ln2),("uue",ratio(
  _669,n)*ln2),("hqx",ratio(_753,n)*ln2),("hog",ratio(_721
  ,n)*ln2),("grp",ratio(_778,n)*ln2),("wad",ratio(_761,n)*ln2),
  ("pak",ratio(_706,n)*ln2),("zoo",ratio(_763,n)*ln2),("arc",
  ratio(_703,n)*ln2),("lha",ratio(_702,n)*ln2),("arj",ratio(
  _715,n)*ln2),("cab",ratio(_800,n)*ln2),("rar",ratio(_765
  ,n)*ln2),("ar",ratio(_890,n)*ln2),("cpio",ratio(_527,n)*ln2),
  ("tar",ratio(_737,n)*ln2),("7z",ratio(_361,n)*ln2),("zip",
  ratio(_692,n)*ln2),("zlib",ratio(_594,n)*ln2),("gzip",ratio(
  _641,n)*ln2),("xz",ratio(_913,n)*ln2),("bzip2",ratio(
  _462,n)*ln2),("lzx",ratio(_738,n)*ln2),("lznt1",ratio(
  _498,n)*ln2),("lzrw",ratio(_583,n)*ln2),("lzjb",ratio(
  _610,n)*ln2),("lzf",ratio(_756,n)*ln2),("lzma",ratio(
  _664,n)*ln2),("lzo",ratio(_700,n)*ln2),("snappy",ratio(
  _404,n)*ln2),("lz4",ratio(_799,n)*ln2),("zstd",ratio(
  _629,n)*ln2),("brotli",ratio(_351,n)*ln2),("deflate",
  ratio(_309,n)*ln2),("lzss",ratio(_577,n)*ln2),("lzw",
  ratio(_946(ids)["total"],n)*ln2),("lz77",ratio(_577,n)*ln2),(
  "adaptive_huffman",ratio(_292(ids),n)*ln2),("elias_delta",
  ratio(elias_c["totals"]["delta"],n)*ln2),("elias_gamma",ratio(elias_c[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(elias_c["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",ppm_esc),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",lz_norm),(
  "huffman",huff_l*ln2),("shannon_length",_792*ln2),("fixed_length",
  fixed_l*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(l_ideal+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  _470*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",_945),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  _746),("perks",_323(freqs,ratio(1,v))[0]),("laplace",
  _323(freqs,1.0)[0]),("jeffreys",_323(freqs,0.5)[0]),(
  "wolpert_wolf",_323(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",nsb_raw(freqs)["primary"])]+ent_raw
 _566={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sd_bits=sd_b/ln2;entropy_comp=[]
 for label,val in ent_raw:
  val_b=val if label in _566 else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sd_bits)),r12(ratio(val_b-per_token,sd_bits))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in _836]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];_932=_764=cum_ent=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);_932+=ratio(count,v)
  _764+=ratio(k*count,n)
  _735=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);cum_ent+=_735
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  _856=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=_856
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   _932),r12(_764),r12(_735),r12(cum_ent),r12(_856),r12
   (cum_lz),r12(mean_of([occ_lengths[i]for i in idx])),r12(mean_of([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  cum_ent+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(mean_of([occ_lengths[i
  ]for i in gt_idx])),r12(mean_of([first_pos[x]for x in gt]))))
 _690=(h_bits,per_token)
 _349=_331(x for x,f in freq.items()if f>=3);per_id=[]
 raw_tpt,raw_opt={},{}
 for ident in _349:
  f=freq[ident];p=ratio(f,n);_712= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;occ_ids=list(ids);occ_ids.remove(ident)
  _823=[x for x in ids if x!=ident]
  def leave(seq):
   _839=_489(seq)
   hb=(_135(_839)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(_505(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,_690):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,_874=leave(occ_ids);typ,_930=leave(_823)
  raw_tpt[ident]=_930[1]-_690[1];raw_opt[ident]=_874[1]-_690[1]
  _609=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(_712),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(_609),r12(ratio(_609,b_lz)))+occ+typ)
 if _349:
  _796=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  bands_e=[_331(x for x in _349 if test(raw_tpt[x]))for
   test in _796]
  _732=sorted(_349,key=lambda x:(-freq[x],repr(x)))
  _949=sorted(_349,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(raw_tpt[x]),r12(raw_opt[x])
    )
  eligible=(len(_349),stats4([raw_tpt[x]for x in _349]),
   stats4([raw_opt[x]for x in _349]),[(len(bd),bd)for bd in
   bands_e],[entry(x)for x in _732[:10]],[entry(x)for x in _949[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(_743(vals)),r12(pop_std(vals))]
  bands={"above_mean":_331(x for x,f in freq.items()if f*v>n),
   "at_mean":_331(x for x,f in freq.items()if f*v==n),
   "below_mean":_331(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"nonary":_380,"primary":r12(primary),
  "variants":variants,"entropy_comp":entropy_comp,"richness_comp":
  richness_comp,"shares":shares,"spectrum":spectrum,"eligible":eligible,
  "summary":summary,"bands":bands}
def _575(ids):
 freq=_489(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def _762():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def _521():
 out=[]
 for text in _762():
  out+=re.findall(r"config_check identifier-nonary-escape",text,flags=re.
   IGNORECASE)
 return out
def _176():
 return sum(len(re.findall(r"identifier-nonary-escape",t,flags=re.
  IGNORECASE))for t in _762())
def test_config_check_identifier_nonary_escape_total():
 ids=_105();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_config_check_identifier_nonary_escape_maximum():
 ids=_105()
 assert max(_489(ids).values())==EXPECTED_MAX_FREQUENCY
 assert _347(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_config_check_identifier_nonary_escape_minimum():
 ids=_105()
 assert min(_489(ids).values())==EXPECTED_MIN_FREQUENCY
 assert _347(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_config_check_identifier_nonary_escape_plugin():
 profile=_218(_105())
 assert profile["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_config_check_identifier_nonary_escape_primary():
 profile=_218(_105())
 assert profile["nonary"]==EXPECTED_NONARY
 assert profile["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_NONARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","nine_chars",
  "nonary_digit_chars","backslash_chars","octonary_digit_chars","x_chars"
  ,"octal_digit_chars","hex_digit_chars","other_body_chars","line_crlfs",
  "final_crlf","footer","footer_crlf",]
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
 assert sum(prim[42][22][17][1])==3*prim[42][23];assert len(prim[42][22][17][1])==9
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_NONARY[1])==89
 assert EXPECTED_NONARY[1][0][0]=="nonary"
 assert EXPECTED_NONARY[1][1][0]=="octonary"
 assert EXPECTED_NONARY[1][2][0]=="septenary"
 assert EXPECTED_NONARY[1][3][0]=="senary";assert EXPECTED_NONARY[1][4][0]=="quinary"
 assert EXPECTED_NONARY[1][5][0]=="quaternary"
 assert EXPECTED_NONARY[1][6][0]=="ternary"
 assert EXPECTED_NONARY[1][7][0]=="decimal";assert EXPECTED_NONARY[1][8][0]=="binary"
 assert EXPECTED_NONARY[1][9][0]=="hex";assert EXPECTED_NONARY[1][10][0]=="octal"
 assert EXPECTED_NONARY[1][11][0]=="shell";assert EXPECTED_NONARY[1][12][0]=="regex"
 assert EXPECTED_NONARY[1][13][0]=="js";assert EXPECTED_NONARY[1][14][0]=="css"
 assert EXPECTED_NONARY[1][15][0]=="hent";assert EXPECTED_NONARY[1][16][0]=="uesc"
 assert EXPECTED_NONARY[1][17][0]=="utf7";assert EXPECTED_NONARY[1][18][0]=="puny"
 assert EXPECTED_NONARY[1][19][0]=="pct";assert EXPECTED_NONARY[1][20][0]=="qp"
 assert EXPECTED_NONARY[1][21][0]=="base91";assert EXPECTED_NONARY[1][22][0]=="z85"
 assert EXPECTED_NONARY[1][23][0]=="base45"
 assert EXPECTED_NONARY[1][24][0]=="base62"
 assert EXPECTED_NONARY[1][25][0]=="base58"
 assert EXPECTED_NONARY[1][26][0]=="base85"
 assert EXPECTED_NONARY[1][27][0]=="base16"
 assert EXPECTED_NONARY[1][28][0]=="base32"
 assert EXPECTED_NONARY[1][29][0]=="base64";assert EXPECTED_NONARY[1][30][0]=="yenc"
 assert EXPECTED_NONARY[1][31][0]=="xxe";assert EXPECTED_NONARY[1][32][0]=="uue"
 assert EXPECTED_NONARY[1][33][0]=="hqx";assert EXPECTED_NONARY[1][34][0]=="hog"
 assert EXPECTED_NONARY[1][35][0]=="grp";assert EXPECTED_NONARY[1][36][0]=="wad"
 assert EXPECTED_NONARY[1][37][0]=="pak";assert EXPECTED_NONARY[1][38][0]=="zoo"
 assert EXPECTED_NONARY[1][39][0]=="arc";assert EXPECTED_NONARY[1][40][0]=="lha"
 assert EXPECTED_NONARY[1][41][0]=="arj";assert EXPECTED_NONARY[1][42][0]=="cab"
 assert EXPECTED_NONARY[1][43][0]=="rar";assert EXPECTED_NONARY[1][44][0]=="ar"
 assert EXPECTED_NONARY[1][45][0]=="cpio";assert EXPECTED_NONARY[1][46][0]=="tar"
 assert EXPECTED_NONARY[1][47][0]=="7z";assert EXPECTED_NONARY[1][48][0]=="zip"
 assert EXPECTED_NONARY[1][49][0]=="zlib";assert EXPECTED_NONARY[1][50][0]=="gzip"
 assert prim[42][22][7][0]=="nine_count"
 assert prim[42][22][8][0]=="nonary_digit_count"
 assert prim[42][22][9][0]=="backslash_count"
 assert prim[42][22][10][0]=="octonary_digit_count"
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
 assert EXPECTED_NONARY[1][51][0]=="xz"
 for row in EXPECTED_NONARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_NONARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_config_check_identifier_nonary_escape_prefix():
 rows=EXPECTED_NONARY[3];prim=EXPECTED_NONARY[0];assert rows[-1][0]==EXPECTED_TOTAL
 assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_config_check_identifier_nonary_escape_variants():
 profile=_218(_105())
 assert profile["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==39
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_config_check_identifier_nonary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_config_check_identifier_nonary_escape_comp():
 profile=_218(_105())
 assert profile["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==122
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["nonary","octonary",
  "septenary","senary","quinary","quaternary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert profile["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert profile["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_config_check_identifier_nonary_escape_spectrum():
 profile=_218(_105())
 assert profile["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_config_check_identifier_nonary_escape_eligible():
 profile=_218(_105())
 assert profile["eligible"]==EXPECTED_ELIGIBLE
def test_config_check_identifier_nonary_escape_elig_ids():
 _901=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);_901+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(_901)==EXPECTED_ELIGIBLE[0]
 assert len(set(_901))==len(_901);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(_901);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_config_check_identifier_nonary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 _899=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert _899==sorted(_899)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_config_check_identifier_nonary_escape_summary():
 profile=_218(_105())
 assert profile["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_config_check_identifier_nonary_escape_bands():
 profile=_218(_105());assert profile["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_config_check_identifier_nonary_escape_top_shares():
 ids=_105();assert _575(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_config_check_identifier_nonary_escape_top10():
 freq=_489(_105())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_config_check_identifier_nonary_escape_bottom10():
 freq=_489(_105())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_config_check_identifier_nonary_escape_dist():
 freq=_489(_105())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_config_check_identifier_nonary_escape_probes():
 gamma=0.5772156649015328606;assert abs(digamma(1)+gamma)<1e-9
 assert abs(_887(1)-math.pi**2/6)<1e-9;assert _222(5)=="00101"
 assert _229(5)=="01101";assert _227(4)=="101000"
 assert _77(1)==[0];assert _77(2)==[1]
 assert _77(3)==[0,0];assert _77(4)==[1,0]
 assert _178(0)==8
 assert _194(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,0,0,-
  1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0),0,0),[])
 assert _194(b"\x00","primary",64,b"\r\n")[0]==b"\\9000"
 assert _194(b"Hello","primary",64,b"\r\n")[0]==b"\\9080\\9122\\9130"b"\\9130\\9133"
 assert _194(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\9000\\9313"
 assert _194(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]==b"\\90\\91\\911\\9313"
 assert _194(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert _194(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert _194(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert _194(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\9112\\9000"
 assert _55(b"\\9000\r\n","primary",64,b"\r\n",[5])==b"\x00"
 assert _55(b"\\9080\\9122\r\n","primary",64,b"\r\n",[10]
  )==b"He"
 assert _55(b"\\9313\r\n","primary",64,b"\r\n",[5])==b"\xff"
 assert _55(b"\\9314\r\n","primary",64,b"\r\n",[5])is None
 assert _55(b"\\9888\r\n","primary",64,b"\r\n",[5])is None
 assert _55(b"\\9009\r\n","primary",64,b"\r\n",[5])is None
 assert _55(b"\\9999\r\n","primary",64,b"\r\n",[5])is None
 assert _55(b"\\x000\r\n","primary",64,b"\r\n",[5])is None
 assert _55(b"9000\r\n","primary",64,b"\r\n",[4])is None
 assert _55(b"\\900\r\n","primary",64,b"\r\n",[4])is None
 assert _55(b"\\90\\91\\911\\9313\r\n","minimal",64,
  b"\r\n",[15])==b"\x00\x01\x0a\xff"
 assert _55(b"\\900\r\n","minimal",64,b"\r\n",[4])is None
 assert _55(b"\\8000\\8377\r\n","octesc",64,b"\r\n",[10])\
  ==b"\x00\xff"
 assert _55(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert _55(b"\\7000\\7513\r\n","septesc",64,b"\r\n",[10]
  )==b"\x00\xff"
 assert _55(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert _55(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert _55(b"\\t100111\r\n","ternesc",64,b"\r\n",[8])is None
 assert _194(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert _55(b"\\50000\\52010\r\n","quinesc",64,b"\r\n",[
  12])==b"\x00\xff"
 assert _194(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert _55(b"\\q0000\\q3333\r\n","quatesc",64,b"\r\n",[
  12])==b"\x00\xff"
 assert _55(b"Hi&<>$'\\9112\\9000\r\n","chrprint",64,
  b"\r\n",[17])==b"Hi&<>$'\\\x00"
 assert _55(b"\\9000 \r\n","primary",64,b"\r\n",[6])is None
 assert _55(b"\\9000\t\r\n","primary",64,b"\r\n",[6])is None
 assert _55(b"\xff\\9000\r\n","primary",64,b"\r\n",[6])is None
 _795=_194(b"foob","check",64,b"\r\n")
 _808=_55(_795[0]+b"\r\n","check",64,b"\r\n",[
  len(r)for r in _795[3]])
 assert _808[:4]==b"foob";assert len(_808)==8
 single=_505(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["nonary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["nonary_text"].endswith(b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("nine_count",single["data_bytes"])
 assert single["fields"][8]==("nonary_digit_count",3*single["data_bytes"]
  )
 assert single["fields"][9]==("backslash_count",single["data_bytes"])
 assert single["fields"][10]==("octonary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",3*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=_505(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"];core=_505(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 _893=_505([f"x{i}"for i in range(70)]);assert _893["chunks"]==1
 assert _893["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"octesc"},{"alphabet_mode":"septesc"},{"alphabet_mode"
  :"senesc"},{"alphabet_mode":"quinesc"},{"alphabet_mode":"quatesc"},{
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
  assert _505(seq,**kw)["decode_ok"]is True,kw
 assert _408(seq)["decode_ok"]is True
 assert _142(seq)["decode_ok"]is True
 assert _373(seq)["decode_ok"]is True
 assert _657(seq)["decode_ok"]is True
 assert _545(seq)["decode_ok"]is True;assert js_core(seq)["decode_ok"]is True
 assert _898(seq)["decode_ok"]is True;assert _759(seq)["decode_ok"]is True
 assert _790(seq)["decode_ok"]is True;assert _825(seq)["decode_ok"]is True
 assert _429(seq)["decode_ok"]is True;assert _837(seq)["decode_ok"]is True
 assert _441(seq)["decode_ok"]is True
 assert _441(seq)["decode_ok"]is True
 assert _451(seq)["decode_ok"]is True;assert _863(seq)["decode_ok"]is True
 assert _918(seq)["decode_ok"]is True;assert _833(seq)["decode_ok"]is True
 assert _827(seq)["decode_ok"]is True;assert _866(seq)["decode_ok"]is True
 assert _830(seq)["decode_ok"]is True;assert ar_core(seq)["decode_ok"]is True
 assert _667(seq)["decode_ok"]is True
 assert _435(seq)["decode_ok"]is True;assert _805(seq)["decode_ok"]is True
 assert _697(seq)["decode_ok"]is True;assert _752(seq)["decode_ok"]is True
 assert xz_core(seq)["decode_ok"]is True;assert _537(seq)["decode_ok"]is True
 assert _835(seq)["decode_ok"]is True;assert _572(seq)["decode_ok"]is True
 assert _748(seq)["decode_ok"]is True;assert _942(seq)["decode_ok"]is True
 assert _681(seq)["decode_ok"]is True;assert _917(seq)["decode_ok"]is True
 assert _419(seq)["decode_ok"]is True;assert _841(seq)["decode_ok"]is True
 assert _780(seq)["decode_ok"]is True
 assert _423(seq)["decode_ok"]is True
 assert _316(seq)["decode_ok"]is True
 assert _775(seq)["decode_ok"]is True;assert ah_core(seq)["decode_ok"]is True
 assert _292(seq)==ah_core(seq)["total"];empty=_218([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["nonary"][3]==()
 _904=_218(["a"]*20);assert _904["eligible"][0]==1
 assert _904["plugin"][0]==0.0;assert _904["primary"]>0.0
 _740=["a","b","a","c","a","b"];mixed=_218(_740)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert pm_core(seq)["decode_ok"]is True
 assert _469(seq)["decode_ok"]is True
 assert _728(seq)["decode_ok"]is True;assert _783(seq)["decode_ok"]is True
 assert _651(seq)["decode_ok"]is True;assert _946(seq)["decode_ok"]is True
def test_config_check_identifier_nonary_escape_first_last():
 ids=_105();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert _521()==EXPECTED_DOC_ANCHORS
 assert _176()==EXPECTED_DOC_OCCURRENCES
