"""Static parity contract (#8835): scripts/closure_report.py identifier-nonary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in closure_report_ident_nonary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from closure_report_ident_nonary_expected import (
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
SCRIPT=ROOT/"scripts"/"closure_report.py";pass;pass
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
def _109():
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
def _491(ids):
 return Counter(ids)
def _318(ids,target):
 return sorted(x for x,f in _491(ids).items()if f==target)
def _770(vals):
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
 return(r12(mean_of(vals)),r12(_770(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def _116(freq):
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
def _939(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def nsb_raw(freqs,n=None,v=None,js=None,_686=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if _686 is None:
  _686=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,_686):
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
_486=0.5772156649015328606
def _132(k):
 _813=sum(1/j for j in range(1,k));psi_k= -_486+_813
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 _909=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*_909
def _121(freq):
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
def _139(ids):
 freq=_491(ids);n,v=len(ids),len(freq)
 _605=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 _446=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in _605],[(label,0.0)for label in
   _446],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=_116(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 panzeri=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+_132(f))for f in freq.
  values())
 _839=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=_839*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  _855=0.0
  for ident,f in freq.items():
   reduced=dict(freq);reduced[ident]-=1;_855+=(f/n)*_116(reduced)
  _684=n*h-(n-1)*_855
 else:
  _684=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 entropy=[("miller_madow",h+corr),("panzeri_treves",panzeri),(
  "grassberger",grassberger),("hausser_strimmer",_121(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",_684)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 s_abund=sum(1 for f in freq.values()if f>10)
 d2_rare=sum(1 for f in freq.values()if 2<=f<=10)
 _545=(s_abund+d2_rare/theta if theta>0 else float(v))
 if _839>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/_839*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/_839+v1/_839*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 _432=(v/_839 if _839>0 else float(v))
 _864=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",_545),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  _432),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return entropy,_864,sd_b
def _376(freqs,beta,n=None,v=None):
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
def _291(freqs,reserve):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or reserve>=1:
  return 0.0
 return-sum((1-reserve)*(f/n)*math.log((1-reserve)*(f/n))for f in freqs)
def wb_full(freqs,reserve,split):
 base=_291(freqs,reserve)
 if reserve>0 and split>0:
  return base+reserve*math.log(split/reserve)
 return base
def _548(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);reserve=v1/(n+v1)if n+v1>0 else 0.0
 return(_291(freqs,reserve),wb_full(freqs,reserve,v1),reserve)
def _642(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def _467(ps,qs):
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
def kn_qs(freqs,_810=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=_810*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-_810,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def _251(freq):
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
 _,_,_,_,c1,c2,c3=_251(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def _593(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return _642(qs),_642(qms),lam
def _315(freq):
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
def _594(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(_642(jm_qs(freqs)),_315(freq))
def _898(freq,_788=5,_810=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>_788 for f in freqs];denom_n=n if n_q is None else n_q
 qs=[(f-_810)/denom_n if s else 0.0 for f,s in zip(freqs,seen)]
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
 return{"h":_642(qs),"alpha":alpha,"r":reserve,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def _366(freq):
 raw=_898(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,_788=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>_788 for f in freqs];denom_n=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/denom_n if s and denom_n else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":_642(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def _629(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def _242(freq,kmax=10,_819=False,use_z=True,_481=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 _883=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(_883):
  q=_883[idx-1]if idx else 0;t=(_883[idx+1]if idx+1<len(_883)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in _883 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if _481 is not None:
  b=_481;a=mean_of([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if _819 else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=mean_of(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def _776(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sgt_raw(freq,kmax=10,_819=False,use_z=True,_481=None,
 reserve=None,_810="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=_242(freq,kmax=kmax,_819=
  _819,use_z=use_z,_481=_481)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if reserve is None else reserve
 def _826(k):
  if _810=="none":
   return float(k)
  if _810=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return _776(k,b)
 fstars=[_826(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":_642(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def _435(freq):
 raw=sgt_raw(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def _133(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def _381(weights):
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
def _58(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def _365(freq):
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
def _162(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=_381(freq);h_bits=_116(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def _270(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def _669(x):
 return math.ceil(math.log2(x))if x>1 else 0
def _566(seq):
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
def lz_bits(seq,_580=None):
 parse=_566(seq);v=(len(set(seq))if _580 is None else _580)
 literal=_669(max(v,1))
 bits=sum(_669(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=_669(max(parse["dict_size"],1))
 return parse,float(bits)
def lz_core(seq):
 n=len(seq);freq=_491(seq)
 h_bits=(_116(freq)/math.log(2)if n else 0.0);parse,bits=lz_bits(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def _565(x):
 return(1,x)if isinstance(x,str)else(0,x)
def _419(seq):
 sent="__sentinel__";present=set(seq)
 while sent in present:
  sent+="_"
 return sent
def _373(ranks):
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
def _72(ranks):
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
def _652(seq,alphabet):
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
def _54(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def _811(seq,_298="first",_907=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=_565)
 if _298=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=_72([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=_419(seq);ext=seq+[sent]
  if _298=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=_373([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=runs_of(last)
 if _907 is not None:
  _354=list(_907)
 elif sent is not None:
  _354=[sent]+alphabet
 else:
  _354=alphabet
 mtf=_652(last,_354)
 h_mtf_bits=_54(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=_54(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 _752=[];idx=primary_index
 for _ in range(m):
  _752.append(last[idx]);idx=lf[idx]
 rebuilt=_752[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  rebuilt==ext,}
def _832(seq,_789=2,method="C",_637=True,_804=None):
 seq=list(seq);n=len(seq);v_final=len(set(seq))
 v_minus=(v_final if _804 is None else _804)
 contexts={o:{}for o in range(_789+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;_516=None
  for order in range(_789,-1,-1):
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
    prob*=factor;_516=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if _516 is None:
   _516= -1;prob*=(1/v_minus if v_minus>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(_516)
  if _637 or _516<0:
   top=_789
  else:
   top=_516
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   counter=contexts[order].setdefault(ctx,Counter());counter[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def _699(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def _885(seq,_668=2,alpha=0.5,prior=0.5,_648=None):
 seq=list(seq);n=len(seq);v_final=len(set(seq))
 v_alpha=(v_final if _648 is None else _648);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def node_of(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(_668,t)+1)]
  for ctx in path:
   node_of(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*v_alpha)if v_alpha>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  _497=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if v_alpha>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*v_alpha))
  _763=None;_736=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==_668:
    new_pw=node["log_pe"]
   else:
    if _763 is not None:
     node["sum_child"]+=(_736-_763)
    new_pw=_699(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;_763,_736=old_pw,new_pw
  delta=nodes[()]["log_pw"]-_497;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def _915(node,depth,_668=2,prior=0.5):
 if depth==_668:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def _484(seq,tie="min_repr",_610="overlap",_788=2,cap=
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
  if _610=="nonoverlap":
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
  if best<_788:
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
def _301(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return _301(a,rules)+_301(b,rules)
def _198(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=_484(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*_669(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def _949(seq,alpha0=0.5,_788=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def _749(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[_749(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  _77=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=_788 and(not guard or _77>st["tc"][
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
def _779(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def _397(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def _892(freq,m,alloc="primary"):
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
def _755(seq,m=None,alloc="primary",_193="asc",forward=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=_491(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if _193=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=_397(freq)
 q=_892(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 _765=(list(range(n))if forward else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in _765:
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
 stack=list(emitted);dstate=x_final;decoded=[];_919=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   _919[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=_919[slot]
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
 _843=list(reversed(seq))if forward else list(seq)
 decode_ok=bool(ok and decoded==_843)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":e_count,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":e_count-len
  (stack),"decoded":decoded}
def _324(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def _782(seq,table_l=None,alloc="primary",_193="asc",
 forward=False,end_state=None,_396=None,spread=2654435761):
 seq=list(seq);freq=_491(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if _193=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=_397(freq)
 q=_892(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=_324(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 _765=(list(range(n))if forward else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in _765:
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
 if _396 is None:
  _396=r_bits
 total_bits=float(_396+e_count)if n else 0.0;stack=list(emitted)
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
 _843=list(reversed(seq))if forward else list(seq)
 decode_ok=bool(ok and decoded==_843 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":e_count,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":e_count if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def _304(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def _283(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=_304(m)
 return q+1+(b-1 if rem<cutoff else b)
def _161(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=_304(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def _294(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return _397(freq)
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
def _433(ids,_756="freq_desc",fixed_m=None,unary="zeros_one"):
 ids=list(ids);freq=_491(ids);order=_294(ids,freq,_756)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if fixed_m is not None:
  m_star=fixed_m
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(_283(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[_283(r,m_star)for r in occ_ranks]
 codewords={x:_161(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=_304(m_star);ok=True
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
def _155(v):
 return 2*(v.bit_length()-1)+1
def _163(v):
 fl=v.bit_length()-1
 return _155(fl+1)+fl
def _180(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def _245(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def _190(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def _238(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return _190(fl+1)+suffix
def _215(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def _76(v):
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
def _230(v):
 return"0"*(v-1)+"1"
_418=(("delta",_238,_163),("gamma",
 _190,_155),("omega",_215,_180)
 ,("fibonacci",_76,_245),("unary",_230,
 lambda v:v))
def _247(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def _268(bits,pos):
 head,pos=_247(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def _274(bits,pos):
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
_208={"delta":_268,"gamma":_247,"omega":
 _274}
def _540(ids,_756="freq_desc",offset=0):
 ids=list(ids);freq=_491(ids);order=_294(ids,freq,_756)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in _418:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=_208[label](bits,pos)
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
def _619(freq,limit=10,_739=False,_838=False,
 _233=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else _669(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=_397(freq);rank={x:i for i,x in enumerate(asc)}
 def sym_key(x):
  return-rank[x]if _838 else rank[x]
 symbols=[(freq[x],0,sym_key(x),x)for x in asc]
 symbols.sort(key=lambda t:(t[0],t[1],t[2]))
 if _233:
  queue=sorted(symbols,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(symbols)
 for _level in range(used,1,-1):
  _858=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];_858.append((a[0]+b[0],1,len(_858),(a,b)))
  merged=symbols+_858
  merged.sort(key=lambda t:(t[0],-t[1]if _739 else t[1],t[2]));queue=merged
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
 ids=list(ids);freq=_491(ids)
 lengths,feasible,used=_619(freq,limit,**kw);codewords={}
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
_895="\uffffNYT"
def _887(counts,distinct,_639,_426,_260):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or _260 is not None:
   weight=counts.get(x,0)+(_260 or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if _426:
  heap.append((_639,0,_895,len(distinct),("leaf",_895)))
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
def _531(seq,bitstring,distinct,width,_640,_639,
 _597,_260):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  include=(_597 or _260 is not None or len(counts)<v)
  root,_paths,_depths=_887(counts,distinct,_639,include,
   _260)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==_895:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(_640):
    return False,pos,len(bitstring)-pos
   symbol=_640[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def ah_core(seq,_639=1.0,_597=False,_474="id_asc",
 _448=False,_269=False,_260=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if _448:
  width=_669(v+1)
 else:
  width=_669(v)
 if _474=="first":
  _640=[]
  for x in seq:
   if x not in _640:
    _640.append(x)
 else:
  _640=list(distinct)
 _802={x:i for i,x in enumerate(_640)};counts={};rows=[];_670=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  _495=x in counts;_341=counts.get(x,0)
  if _269:
   counts[x]=_341+1
  include=(_597 or _260 is not None or len(counts)<v)
  _root,paths,_depths=_887(counts,distinct,_639,include,
   _260)
  if _495:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if _260 is not None or _495 or _269:
   code=paths[x]
   if _495:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   _916=paths[_895];fixed=format(_802[x],"b").zfill(width)if width else""
   code=_916+fixed;split[0]+=len(_916);split[1]+=width
  if not _495:
   first_bits[x]=len(code)
  cum+=len(code);_670.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,_495,_341,code,len(code),cum))
  if not _269:
   counts[x]=_341+1
 bitstring="".join(_670)
 _309=(_597 or _260 is not None or len(counts)<v)
 _root,final_paths,final_depths=_887(counts,distinct,_639,
  _309,_260)
 if _269:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=_531(seq,bitstring,distinct,width,
   _640,_639,_597,_260)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def _288(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=_669(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;heapify=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,_895,v,nyt))
  heapify(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);_812=c1 or c2
   if _812:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    _812))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def _618(seq,i,window,max_len,overlap,_436):
 n=len(seq);_837,best_d=0,0;max_ell=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=max_ell if overlap else min(max_ell,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>_837 or(_436 and ell==_837 and ell>0):
   _837,best_d=ell,d
   if _837==max_ell and not _436:
    break
 return _837,best_d
def _743(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,_436=False,_348=True,_603=True,_303=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=_669(v)if v>1 else 0;_558=(1 if _348 else 0)+width
 _734=_669(window)if window>1 else 0
 _913=_669(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_d_next=_618(seq,i+1,window,max_len,overlap,_436
    )
   if _899>=ell+1:
    _340=True
  if _340:
   charge=_558;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if _603 else 0)+_734+_913);cum+=charge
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
def _394(seq,order):
 freq=_491(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return _397(freq)
def _538(codes,initial,offset=0,cap=None,_902=None,_571=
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
  out.extend(cur);skip=(_571 is not None and len(prev)>=_571)
  if not skip:
   if cap is not None and _902=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and _902=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def _918(seq,order="sorted",offset=0,cap=None,_902=None,
 _571=None,_592="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=_394(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if _571 is not None and len(w)>=_571:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and _902=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and _902=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,_phrase,next_at in raw:
  if _592=="fixed_final":
   width=_669(max(2,final_size))
  elif _592=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,_669(vv))
  elif _592=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,_669(next_at+1))
  else:
   width=max(1,_669(next_at))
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
 dec=_538([e[2]for e in emissions],initial,offset=offset,cap=cap,
  _902=_902,_571=_571)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def _62(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);_658=limit if feasible else _669(m)
 order={x:i for i,x in enumerate(alphabet)}
 symbols=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(symbols)
 for _level in range(_658,1,-1):
  _858=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];_858.append((a[0]+b[0],1,len(_858),(a,b)))
  queue=sorted(symbols+_858,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def _550(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def _412(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,_436=False,header_mode="primary",_507=4,_859=15,
 _824=False,_588=False,_848=False,_413=False,
 _85=None):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _413:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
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
 if _848:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=_62(freq,alphabet,_859)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=_550(lengths,alphabet)
  _827={x:codes[x]for x in ll_alphabet if x in codes}
  _553={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if _824:
   w_ll=_669(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=_62(ll_freq,ll_alphabet,_859)
  if _588:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=_62(dist_freq,dist_alphabet,_859)
  _827=_550(ll_lengths,ll_alphabet)
  _553=_550(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif _848:
  header=3+_507*len(alphabet)
 else:
  _561=(len(ll_alphabet)if _85 is None else
   _85)
  header=(3+_507*_561+_507*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;_552=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   _552.append(_827[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);_552.append(_827[("len",ell)])
   _552.append(_553[arg])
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
 _552.append(_827[("eob",)]);bits="".join(_552)
 rev_ll={c:x for x,c in _827.items()}
 _932={c:x for x,c in _553.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in _932),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in _932:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=_932[hit_d]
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
def _159(seq,pos,_275,mode):
 if mode=="single":
  return 0
 if _275:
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
  if _275:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def _69(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def _420(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,_436=False,_368="primary",_747=4,_507=4
 ,header_mode="primary",_859=15,_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _413:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _328=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _676=pending[0][0]if pending else start
   _328.append((_676,list(pending),ell,arg));pending=[]
 if pending:
  _328.append((pending[0][0],list(pending),0,0))
 n_ctx=_69(_368);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};_275=True
 for _start,lits,_ell,_d in _328:
  for pos1,sym in lits:
   ctx=_159(seq,pos1-1,_275,_368);_275=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[_62(lit_freq[c],distinct,64 if _859 is
  None else _859)for c in range(n_ctx)]
 _689=[_550(lit_lengths[c],distinct)for c in range(n_ctx)]
 _679=sorted({(len(lits),ell)for _s,lits,ell,_d in _328})
 cmd_alphabet=_679+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in _328:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=_62(cmd_freq,cmd_alphabet,64 if _859 is
  None else _859)
 _691=_550(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(_747)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*_747;explicit=0;_326=[]
 for _s,_lits,ell,d in _328:
  if not ell:
   _326.append(None)
   continue
  if _747 and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;_326.append(sym)
  if _747:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:_747]
 dist_lengths=_62(dist_freq,dist_alphabet,64 if _859
  is None else _859)
 _553=_550(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+_507*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;_552=[]
 for idx,(start,lits,ell,d)in enumerate(_328,1):
  pair=(len(lits),ell);cmd_len=cmd_lengths[pair];_552.append(_691[pair])
  _933=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   _933.append(ln);_552.append(_689[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  _850=0
  if ell:
   sym_d=_326[idx-1];_850=dist_lengths[sym_d]
   _552.append(_553[sym_d]);_627=start+len(lits)
   for j in range(ell):
    allocated[_627-1+j]+=(cmd_len+_850)/ell
    covered_counts[seq[_627-1+j]]+=1
  charge=cmd_len+sum(_933)+_850;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),cmd_len,
   _850,tuple(_933),sum(_933),charge,payload))
  _371=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);_371+=seq[cs-1:cs-1+ell]
  for x in set(_371):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 _552.append(_691[("eob",)]);bits="".join(_552)
 rev_cmd={c:x for x,c in _691.items()}
 rev_lit=[{c:x for x,c in codes.items()}for codes in _689]
 _932={c:x for x,c in _553.items()}
 max_cmd=max((len(c)for c in rev_cmd),default=0)
 max_lit=[max((len(c)for c in rev),default=0)for rev in rev_lit]
 _840=max((len(c)for c in _932),default=0)
 def _948(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;_875=[];_88=True
 while True:
  sym,pos2=_948(rev_cmd,pos,max_cmd)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if _368=="single":
    ctx=0
   elif _88:
    base=0;ctx=(2*base+(len(decoded)%2)if _368=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if _368=="primary":
     ctx=base
    elif _368=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   _88=False;lit,pos2=_948(rev_lit[ctx],pos,max_lit[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=_948(_932,pos,_840)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(_875):
     ok=False
     break
    d=_875[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if _747:
    _875=[d]+[x for x in _875 if x!=d];_875=_875[:_747]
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
def _649(weights,alphabet,table_l):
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
def _715(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,_436=False,_747=3,fse_l=4096,_385="fse",
 _507=4,header_mode="primary",_859=15,_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _413:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _942=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _693=pending[0][0]if pending else start
   _942.append((_693,list(pending),ell,arg));pending=[]
 if pending:
  _942.append((pending[0][0],list(pending),0,0))
 _246=[];_500=[]
 for _s,lits,_ell,_d in _942:
  for pos1,sym in lits:
   _246.append(pos1);_500.append(sym)
 lit_n=len(_500);lit_freq=Counter(_500);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=_649(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,64 if _859 is
   None else _859)
  for pos1,sym in zip(_246,_500):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  _438=list(_500);fse_ok=True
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
   x=_500[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[_246[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;_438=[]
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
   _438.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and _438==_500 and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in _942})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in _942);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in _942 if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in _942 if ell);ring=[]
 ring_hits=[0]*_747;explicit=0;repeat_n=0;_608=[]
 for _s,_lits,ell,d in _942:
  if not ell:
   _608.append(None)
   continue
  if _747 and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  _608.append(sym)
  if _747:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:_747]
 _630={s for s in _608 if s}
 of_alphabet=([("R",k+1)for k in range(_747)if("R",k+1)in _630
  ]+sorted((s for s in _630 if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in _608 if s)
 limit=64 if _859 is None else _859
 ll_lengths=_62(ll_freq,ll_alphabet,limit)
 ml_lengths=_62(ml_freq,ml_alphabet,limit)
 of_lengths=_62(of_freq,of_alphabet,limit)
 _827=_550(ll_lengths,ll_alphabet)
 _936=_550(ml_lengths,ml_alphabet)
 _894=_550(of_lengths,of_alphabet)
 _108=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+_507*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*_108)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _901=0;_654=0;_552=[];_505=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(_942,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=_608[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+_505
  if ell:
   _627=start+ll
   for j in range(ell):
    allocated[_627-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[_627-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;_654+=charge
  _901+=ll_len+ml_len+of_len;_552.append(_827[ll])
  if ell:
   _552.append(_936[ell]);_552.append(_894[of_sym])
  _590=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,_590,lit_nb,ll_len,ml_len,
   of_len,charge,_654))
  _371=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;_371+=seq[cs-1:cs-1+ell]
  for x in set(_371):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];_901+=eob_len;_552.append(_827[("eob",)])
 bits="".join(_552);payload=lit_bits+_901
 rev_ll={c:x for x,c in _827.items()};rev_ml={c:x for x,c in _936.items()}
 rev_of={c:x for x,c in _894.items()}
 def _948(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];_794=list(_438);pos=0;ok=fse_ok;_875=[]
 while ok:
  sym,pos2=_948(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(_794):
   ok=False
   break
  decoded.extend(_794[:ll]);_794=_794[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=_948(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=_948(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(_875):
    ok=False
    break
   d=_875[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if _747:
   _875=[d]+[x for x in _875 if x!=d];_875=_875[:_747]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not _794 and pos==_901==len(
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
def _879(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,_436=False,_316=16,_385="fixed",_622=
 8,header_mode="primary",_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 width_v=max(1,_669(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _413:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _942=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _693=pending[0][0]if pending else start
   _942.append((_693,list(pending),ell,arg));pending=[]
 if pending:
  _942.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _942 for _p,sym in lits)
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _672(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_654=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(_942,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*_672(ll);ml_ext=8*_672(ell-4)if ell else 0
  _851=_316 if ell else 0
  charge=(_622+ll_ext+ml_ext+_851+lit_bits);_654+=charge
  split["token"]+=_622;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=_851;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   _627=start+ll;per=(_622+ll_ext+ml_ext+_851)/ell
   for j in range(ell):
    allocated[_627-1+j]+=per;covered_counts[seq[_627-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,_622,lit_bits,ll_ext,ml_ext,
   _851,charge,_654))
  _371=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;_371+=seq[cs-1:cs-1+ell]
  for x in set(_371):
   covering_counts[x]+=1
 payload=_654;decoded=[]
 _794=[sym for _s,lits,_e,_d in _942 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _942:
  ll=len(lits)
  if ll>len(_794):
   ok=False
   break
  decoded.extend(_794[:ll]);_794=_794[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not _794)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _427(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,_436=False,_768="cheapest",_385="fixed",
 _255="primary",_944="primary",_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 width_v=max(1,_669(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _413:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _682=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   if pending:
    _682.append((pending[0][0],list(pending),0,0));pending=[]
   _682.append((start,[],ell,arg))
 if pending:
  _682.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _682 for _p,sym in lits)
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _707(ll):
  if _944=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def _470(ell,d):
  if _768=="copy2":
   return 24,"copy_2"
  if _768=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if _255!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _654=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(_682,1):
  if lits:
   ll=len(lits);tag=8*_707(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;_654+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    _654))
   _371=[sym for _p,sym in lits]
  else:
   charge,label=_470(ell,d);_654+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,_654))
   _371=seq[start-1:start-1+ell]
  for x in set(_371):
   covering_counts[x]+=1
 payload=_654;decoded=[]
 _794=[sym for _s,lits,_e,_d in _682 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _682:
  ll=len(lits)
  if ll>len(_794):
   ok=False
   break
  decoded.extend(_794[:ll]);_794=_794[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not _794)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _863(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,_436=False,_768="cheapest",_385="fixed",
 header_mode="primary",_944="primary",_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 width_v=max(1,_669(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _413:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _682=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   if pending:
    _682.append((pending[0][0],list(pending),0,0));pending=[]
   _682.append((start,[],ell,arg))
 if pending:
  _682.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _682 for _p,sym in lits)
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _707(ll):
  if _944=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def _470(ell,d):
  if _768=="medium":
   return 24,"medium_copy"
  if _768=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 _606=0
 if header_mode!="excluded":
  _606=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _654=0
 split={"header":_606//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":_606//2}
 for idx,(start,lits,ell,d)in enumerate(_682,1):
  if lits:
   ll=len(lits);tag=8*_707(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;_654+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    _654))
   _371=[sym for _p,sym in lits]
  else:
   charge,label=_470(ell,d);_654+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,_654))
   _371=seq[start-1:start-1+ell]
  for x in set(_371):
   covering_counts[x]+=1
 payload=_654;decoded=[]
 _794=[sym for _s,lits,_e,_d in _682 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _682:
  ll=len(lits)
  if ll>len(_794):
   ok=False
   break
  decoded.extend(_794[:ll]);_794=_794[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=_606+payload;ok=bool(ok and decoded==seq and not _794)
 return{"total":total,"header":_606,"preamble":_606,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _677(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,_436=False,_834=4,_385="fixed",header_mode=
 "primary",_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 width_v=max(1,_669(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _413:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;_643=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _654=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];_774= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;_371=[arg]
  else:
   d=arg;_947=_669(ell)
   if _834>0 and d in ring:
    _774=ring.index(d);charge=4+_947;split["rep_match"]+=charge
   else:
    _774= -1;charge=20+_947;split["explicit_match"]+=charge
   if _834>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[_834:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   _371=seq[start-1:start-1+ell]
  _654+=charge
  elements.append((idx,kind,start,ell,d,_774,charge,_654))
  for x in set(_371):
   covering_counts[x]+=1
 payload=_654;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=_643+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":_643,"preamble":_643,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def _877(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,_436=False,run_cap=32,_385="fixed",header_mode=
 "primary",_788=8,_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 width_v=max(1,_669(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _413:
   raw.append(("literal",i));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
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
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_654=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;_391=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+_391;split["control"]+=8;split["literal_payload"]+=_391
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   _371=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,_654+charge))
  else:
   _k,start,d,ell=item
   if ell<=_788:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _371=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,_654+charge))
  _654+=charge
  for x in set(_371):
   covering_counts[x]+=1
 payload=_654;decoded=[];ok=True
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
 False,_436=False,block=8,_385="fixed",header_mode=
 "primary",match_charge=16,_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 width_v=max(1,_669(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _413:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;items_n=len(raw)
 blocks=(items_n+block-1)//block if items_n else 0;full_blocks=items_n//block
 partial_items=items_n%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();_654=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  _450=block if idx<=full_blocks*block else partial_items
  _547=8.0/_450 if _450 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+_547
   allocated[start]+=charge;_371=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_547;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _371=seq[start:start+ell]
  _654+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),_654 if _654!=int(_654)else int(
   _654)))
  for x in set(_371):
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
def _772(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,_436=False,block=8,_385="fixed",header_mode=
 "primary",match_charge=16,_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 width_v=max(1,_669(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _413:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=_618(seq,i,window,max_len,overlap,_436)
  _340=ell<min_match
  if lazy and not _340 and i+1<n:
   _899,_dn=_618(seq,i+1,window,max_len,overlap,_436)
   if _899>=ell+1:
    _340=True
  if _340:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;items_n=len(raw)
 blocks=(items_n+block-1)//block if items_n else 0;full_blocks=items_n//block
 partial_items=items_n%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();_654=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  _450=block if idx<=full_blocks*block else partial_items
  _547=8.0/_450 if _450 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+_547
   allocated[start]+=charge;_371=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_547;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _371=seq[start:start+ell]
  _654+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),_654 if _654!=int(_654)else int(
   _654)))
  for x in set(_371):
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
def _321(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def _602(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,_436=False,block=8,_385="fixed",header_mode=
 "primary",match_charge=16,_413=False,_91=None):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 width_v=max(1,_669(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if _413:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=_91 if _91 else _321(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=_618(chunk,i,eff_w,cap,overlap,_436);_340=ell<min_match
   if lazy and not _340 and i+1<len(chunk):
    lb2=_91 if _91 else _321(i+1)
    _899,_dn=_618(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,_436)
    if _899>=ell+1:
     _340=True
   if _340:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _385=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 _178=[0]*len(chunks)
 for item in raw:
  _178[item[0]]+=1
 blocks=sum((c+block-1)//block for c in _178)
 full_blocks=sum(c//block for c in _178)
 partial_blocks=sum(1 for c in _178 if c%block)
 partial_items=_178[-1]%block if _178 else 0;_841=Counter()
 _451=[];_600=[]
 for item in raw:
  ci=item[0];_352=_841[ci];_841[ci]+=1;bi=_352//block
  _600.append((ci,bi))
 _459=Counter(_600);block_starts=[];_423=set()
 for item,key in zip(raw,_600):
  if key not in _423:
   _423.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _654=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 _219=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  _547=8.0/_459[_600[idx-1]]
  _351=(16.0/_178[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+_547+_351;allocated[start]+=charge
   _371=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_547+_351
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _371=seq[start:start+ell]
  _219[ci]+=base;_654+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),_654 if _654!=int(_654)else
   int(_654)))
  for x in set(_371):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  cblocks=(_178[ci]+block-1)//block
  _219[ci]+=8*cblocks+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),_178[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),_219[ci])for ci in range(len(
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
def _796(of,ring,_425):
 if _425 and of in ring:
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
 if _425:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def _886(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,_436=False,_425=True,_385=
 "huffman",header_mode="primary",_562=0,_413=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 _802={x:i for i,x in enumerate(distinct)}
 width_v=max(1,_669(v))if v>1 else 1
 _601=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(_601):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if _413:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,_802[block[i]],None
     ))
    i+=1
    continue
   ell,d=_618(block,i,window,max_len,overlap,_436)
   _340=ell<min_match
   if lazy and not _340 and i+1<len(block):
    _899,_dn=_618(block,i+1,window,max_len,overlap,_436)
    if _899>=ell+1:
     _340=True
   if _340:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,_802[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=_796(d,ring,_425);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 _172=[0]*len(_601)
 for item in raw:
  _172[item[0]]+=1
 _367=[];_223=[];block_headers=[]
 for bi in range(len(_601)):
  items=[r for r in raw if r[0]==bi];_671=Counter(r[9]for r in items)
  _814=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=_381(_671);ll,_,_=_381(_814)
  _367.append(ml);_223.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   _671)+4*len(_814))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_654=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 _234=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and _385=="fixed":
   _680=width_v
  else:
   _680=_367[bi][sym]
  _430=_223[bi][ls]if ls is not None else 0
  _559=extra+(_562 if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=_680;split["length_tree"]+=_430
  split["extra_offset"]+=_559;_509=_680+_430+_559
  element_bases.append(_509)
  _351=(block_headers[bi]/_172[bi]if _172[
   bi]else 0.0)
  charge=_509+_351
  if kind=="literal":
   allocated[start]+=charge;_371=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _371=seq[start:start+ell]
  _234[bi]+=_509;_654+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),_654 if _654!=int(
   _654)else int(_654)))
  for x in set(_371):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(_601):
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
     if _425:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if _425:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),_172[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),_234[bi])for bi in range(len(
  _601)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(_601),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in _367),"length_distinct":sum(
  len(x)for x in _223),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def _78(run_len):
 bits=bin(run_len+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def _624(seq,block_size=4096,use_bwt=True,use_mtf=True,use_rle=True
 ,_228=False,group_size=50,header_mode="primary",_521=
 False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq))
 _601=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];mtf_all=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];_333=0;_654=0.0;decoded=[];ok=True
 for bi,block in enumerate(_601):
  base=bi*block_size;_236=_397(set(block));sent=_419(block)
  if _228:
   alphabet=[sent]+_236
  else:
   alphabet=_236+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if use_bwt:
   ext=block+[sent];order=_72([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   _482=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   _482=[base+j for j in range(len(block))]
  if use_mtf:
   mtf=_652(last,alphabet)
  else:
   mtf=[]
  mtf_all.extend(mtf)
  _140=([ln for val,ln in runs_of(mtf)if val==0]if use_mtf
   else[])
  zero_runs.extend(_140);coded=[]
  if use_mtf:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and use_rle:
     run_len=1
     while j+run_len<len(mtf)and mtf[j+run_len]==0:
      run_len+=1
     cover=tuple(range(j,j+run_len))
     for sym in _78(run_len):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=run_len
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;_490=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;_490=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if _521:
   width=max(1,_669(_490))if _490>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    _490)}
   _555=0
  else:
   lengths=_62(freq,list(range(_490)),20);_555=5
   _866=lengths[0]
   for sym in range(_490):
    _555+=1+2*abs(lengths[sym]-_866);_866=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(_490))
  groups= -(-len(coded)//group_size);_333+=groups;_257=3+15+groups
  _522=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  _536=sum(lengths[sym]for sym,_k,_c in coded)
  _924=(_522+_257+_555);block_headers.append(_522)
  block_overheads.append(_924);split["block_header"]+=_522
  split["selector"]+=_257;split["table_header"]+=_555
  split["coded"]+=_536
  per_block.append((bi,len(block),a_size,primary_index,len(
   _140),len(coded),groups,_924+_536))
  spread=(_924+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+_924/len(coded);_654+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),_654 if _654!=int(_654)else
    int(_654)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);_690=set()
   for j in cover:
    pos=_482[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;_690.add(seq[pos])
   for x in _690:
    covering_counts[x]+=1
  if use_mtf:
   for j,v in enumerate(mtf):
    if v==0 and _482[j]is not None:
     covered_counts[seq[_482[j]]]+=1
  symbols=[sym for sym,_k,_c in coded]
  if _521:
   bitstr="".join(format(sym,"b").zfill(width)for sym in symbols)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=_550(lengths,list(range(_490)))
   bitstr="".join(codes[sym]for sym in symbols)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=symbols or consumed!=_536:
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
   lst=list(alphabet);_888=[]
   for idx in mtf_out:
    x=lst[idx];_888.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   _888=[alphabet[sym]for sym in got if sym!=eob]
  if use_bwt:
   starts={}
   for pos,x in enumerate(sorted(_888,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in _888:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   _752=[];idx=primary_index
   for _ in range(len(_888)):
    _752.append(_888[idx]);idx=lf[idx]
   rebuilt=_752[::-1];_694=rebuilt[:-1]
   if rebuilt!=ext:
    ok=False
  else:
   _694=_888
  if _694!=block:
   ok=False
  decoded.extend(_694)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(_601),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":mtf_all,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":_333,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def _142(value):
 return 8*(-(-max(1,value.bit_length())//7))
def xz_core(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,_436=False,_834=4,_130=
 False,_87=True,_546="choice",container_mode=
 "primary",_308=2):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 wlit=max(1,_669(v))if v else 0
 _641=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;_654=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(_641):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=_618(chunk,i,window,max_len,overlap,_436)
   _340=ell<min_match
   if lazy and not _340 and i+1<m:
    _899,_dn=_618(chunk,i+1,window,max_len,overlap,_436)
    if _899>=ell+1:
     _340=True
   if _340:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];_622=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=_308+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    _947=_669(ell)
    if _834>0 and arg in ring:
     slot=ring.index(arg);charge=4+_947;tkind="rep_match"
    else:
     slot= -1;charge=20+_947;tkind="explicit_match"
    if _834>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[_834:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   _622+=charge
  props=8 if(_87 or ci==0)else 0;_493=40+props
  _339=_622+32;_297=24;_206=m*wlit
  if _546=="uncompressed":
   choice="uncompressed"
  elif _546=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if _493+_339<=_297+
    _206 else"uncompressed")
  if _130 or ci==0:
   reset="dict+state+props"
  elif _87:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   _522=_493;_391=_339
  else:
   _522=_297;_391=_206;reset="uncompressed"
  chunk_headers+=_522;chunk_payloads+=_391
  savings=(_297+_206-_522-_391)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   _522,_391,savings))
  counts[choice+"_chunk"]+=1;spread=_522/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   _613=32/m
   for t in range(m):
    allocated[base+t]+=_613
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;_654+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,_654))
    element_bases.append(charge);_371=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(_371):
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
   _654+=_391
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    _391,_654))
   element_bases.append(_391)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 _529=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+_529)//8
  )
 varints=(_142(1),_142(unpadded),_142(n)
  )
 _725=8+sum(varints);_666=_725+(-_725)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":_529,"index":_666,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(_641),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
_191=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
_138=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
_174=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
_117=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def _114(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(_191)-1):
  if _191[idx]<=ml<_191[idx+1]:
   return(257+idx,_191[idx],_138[idx])
 return 285,258,0
def _95(of):
 of=min(max(of,1),32768)
 for idx in range(len(_174)-1):
  if _174[idx]<=of<_174[idx+1]:
   return(idx,_174[idx],_117[idx])
 return(29,_174[29],_117[29])
def _726(lengths):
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
def _735(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_436=False,_557="dynamic",container_mode="primary",
 _468=None,_97=0):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 wlit=max(1,_669(v))if v else 0
 if _468:
  chunks=[seq[i:i+_468]for i in range(0,n,_468)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 _654=0;decoded=[];ok=True;_945=tuple(0 for _ in range(286))
 _620=tuple(0 for _ in range(30));_946=tuple(0 for _ in range(19))
 _744=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_468 if _468 else 0);m=len(chunk)
  _214=_397(set(chunk))
  sym_of={x:i for i,x in enumerate(_214)};raw=[]
  if _557=="stored":
   raw=[]
  elif _557=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_618(chunk,i,window,max_len,overlap,_436);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _899,_dn=_618(chunk,i+1,window,max_len,overlap,_436
      )
     if _899>=ell+1:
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
    ll_freq[_114(ell)[0]]+=1;dist_freq[_95(arg)[0]]+=1
  if _557!="stored":
   ll_freq[256]+=1
  if _557 in("dynamic","static"):
   _389=_62(ll_freq,list(range(286)),15)
   _217=_62(dist_freq,list(range(30)),15)
  elif _557=="fixed":
   _389={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _217={x:5 for x in range(30)}
  else:
   _389={x:0 for x in range(286)};_217={x:0 for x in range(30)}
  ll_list=[_389[x]for x in range(286)]
  _705=[_217[x]for x in range(30)]
  if _557 in("dynamic","static"):
   rle=_726(ll_list+_705);cl_freq=Counter(sym for sym,_t,_e in rle)
   _311=_62(cl_freq,list(range(19)),7)
   table=sum(_311[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _557=="fixed":
   rle=[];_311={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_311={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _945=tuple(ll_list);_620=tuple(_705)
   _946=tuple(_311[x]for x in range(19));_744=list(rle)
  _622=0;_574=0;_358=0
  if _557=="stored":
   _622=m*wlit;_654+=_622
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_622,
    _654))
   element_bases.append(_622)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_389[sym_of[arg]];_574+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_114(ell);dsym,_db,dextra=_95(arg)
     charge=(_389[lsym]+lextra+_217[dsym]+dextra);_358+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _371=chunk[start:start+ell]
     for x in set(_371):
      covering_counts[x]+=1
     for x in _371:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _622+=charge;_654+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _654))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _836=(0 if _557=="stored"else _389[256])
  if _557!="stored":
   _654+=_836
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_836,
    _654))
   element_bases.append(_836);counts["eob"]+=1
  if _557=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_622+_836))%8
  gzip_header=80+_97;trailer=64;_306=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   _306=0
  _399=(gzip_header+block_header+_306+_622+
   _836+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=_306;split["tokens"]+=_622;split["eob"]+=_836
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,_574+_358,_574,_358
   ,gzip_header,block_header,_306,_622,_836,padding,
   trailer,_399))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_945
  ,"dist_lengths":_620,"cl_lengths":_946,"rle":_744,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def _673(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_436=False,_557="dynamic",container_mode="primary",
 _468=None,_97=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 wlit=max(1,_669(v))if v else 0
 if _468:
  chunks=[seq[i:i+_468]for i in range(0,n,_468)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 _654=0;decoded=[];ok=True;_945=tuple(0 for _ in range(286))
 _620=tuple(0 for _ in range(30));_946=tuple(0 for _ in range(19))
 _744=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_468 if _468 else 0);m=len(chunk)
  _214=_397(set(chunk))
  sym_of={x:i for i,x in enumerate(_214)};raw=[]
  if _557=="stored":
   raw=[]
  elif _557=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_618(chunk,i,window,max_len,overlap,_436);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _899,_dn=_618(chunk,i+1,window,max_len,overlap,_436
      )
     if _899>=ell+1:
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
    ll_freq[_114(ell)[0]]+=1;dist_freq[_95(arg)[0]]+=1
  if _557!="stored":
   ll_freq[256]+=1
  if _557 in("dynamic","static"):
   _389=_62(ll_freq,list(range(286)),15)
   _217=_62(dist_freq,list(range(30)),15)
  elif _557=="fixed":
   _389={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _217={x:5 for x in range(30)}
  else:
   _389={x:0 for x in range(286)};_217={x:0 for x in range(30)}
  ll_list=[_389[x]for x in range(286)]
  _705=[_217[x]for x in range(30)]
  if _557 in("dynamic","static"):
   rle=_726(ll_list+_705);cl_freq=Counter(sym for sym,_t,_e in rle)
   _311=_62(cl_freq,list(range(19)),7)
   table=sum(_311[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _557=="fixed":
   rle=[];_311={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_311={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _945=tuple(ll_list);_620=tuple(_705)
   _946=tuple(_311[x]for x in range(19));_744=list(rle)
  _622=0;_574=0;_358=0
  if _557=="stored":
   _622=m*wlit;_654+=_622
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_622,
    _654))
   element_bases.append(_622)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_389[sym_of[arg]];_574+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_114(ell);dsym,_db,dextra=_95(arg)
     charge=(_389[lsym]+lextra+_217[dsym]+dextra);_358+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _371=chunk[start:start+ell]
     for x in set(_371):
      covering_counts[x]+=1
     for x in _371:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _622+=charge;_654+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _654))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _836=(0 if _557=="stored"else _389[256])
  if _557!="stored":
   _654+=_836
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_836,
    _654))
   element_bases.append(_836);counts["eob"]+=1
  if _557=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_622+_836))%8
  zlib_header=16+_97;trailer=32;_306=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   _306=0
  _399=(zlib_header+block_header+_306+_622+
   _836+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=_306;split["tokens"]+=_622;split["eob"]+=_836
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,_574+_358,_574,_358
   ,zlib_header,block_header,_306,_622,_836,padding,
   trailer,_399))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_945
  ,"dist_lengths":_620,"cl_lengths":_946,"rle":_744,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def _893(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_436=False,_557="dynamic",container_mode="primary",
 _468=None,_97=0):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 wlit=max(1,_669(v))if v else 0
 if _468:
  chunks=[seq[i:i+_468]for i in range(0,n,_468)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 _654=0;decoded=[];ok=True;_945=tuple(0 for _ in range(286))
 _620=tuple(0 for _ in range(30));_946=tuple(0 for _ in range(19))
 _744=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_468 if _468 else 0);m=len(chunk)
  _214=_397(set(chunk))
  sym_of={x:i for i,x in enumerate(_214)};raw=[]
  if _557=="stored":
   raw=[]
  elif _557=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_618(chunk,i,window,max_len,overlap,_436);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _899,_dn=_618(chunk,i+1,window,max_len,overlap,_436
      )
     if _899>=ell+1:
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
    ll_freq[_114(ell)[0]]+=1;dist_freq[_95(arg)[0]]+=1
  if _557!="stored":
   ll_freq[256]+=1
  if _557 in("dynamic","static"):
   _389=_62(ll_freq,list(range(286)),15)
   _217=_62(dist_freq,list(range(30)),15)
  elif _557=="fixed":
   _389={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _217={x:5 for x in range(30)}
  else:
   _389={x:0 for x in range(286)};_217={x:0 for x in range(30)}
  ll_list=[_389[x]for x in range(286)]
  _705=[_217[x]for x in range(30)]
  if _557 in("dynamic","static"):
   rle=_726(ll_list+_705);cl_freq=Counter(sym for sym,_t,_e in rle)
   _311=_62(cl_freq,list(range(19)),7)
   table=sum(_311[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _557=="fixed":
   rle=[];_311={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_311={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _945=tuple(ll_list);_620=tuple(_705)
   _946=tuple(_311[x]for x in range(19));_744=list(rle)
  _622=0;_574=0;_358=0
  if _557=="stored":
   _622=m*wlit;_654+=_622
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_622,
    _654))
   element_bases.append(_622)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_389[sym_of[arg]];_574+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_114(ell);dsym,_db,dextra=_95(arg)
     charge=(_389[lsym]+lextra+_217[dsym]+dextra);_358+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _371=chunk[start:start+ell]
     for x in set(_371):
      covering_counts[x]+=1
     for x in _371:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _622+=charge;_654+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _654))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _836=(0 if _557=="stored"else _389[256])
  if _557!="stored":
   _654+=_836
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_836,
    _654))
   element_bases.append(_836);counts["eob"]+=1
  if _557=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_622+_836))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=_97 if mi==0 else 0;_306=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   _306=0
  _399=(local_header+central_directory+eocd+extra+block_header+
   _306+_622+_836+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=_306;split["tokens"]+=_622;split["eob"]+=_836
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,_574+_358,_574,_358
   ,local_header,block_header,_306,_622,_836,padding,
   central_directory,eocd,extra,_399))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_945
  ,"dist_lengths":_620,"cl_lengths":_946,"rle":_744,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if _557=="stored"else 8)}
_485=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def _455(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(_485,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def _293(header):
 return sum(header)
def _896(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",_585=None):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if _585:
  chunks=[seq[i:i+_585]for i in range(0,n,_585)]or[[]]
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
 _273=0;_510=0
 if fmt in("pax","longname"):
  _273=1;_510=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _160=0;_302=0;_237=0;_522=0;_179=0
 _654=0;decoded=[];ok=True;_390=None;_572=0;_874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   _941=m*wlit;data_bytes=dict_bytes+(_941+7)//8;data_bits=_941
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  _401=((data_bytes+511)//512)*512 if data_bytes else 0
  _695=_401-data_bytes
  hdr=_455(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   _390=hdr;_572=data_bytes
  _522+=4096;_179+=8*_401;_160+=data_bits
  _302+=byte_pad;_237+=_695;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=_401//512
  _785.append((ei,m,fmt,data_mode,m,4096,8*_401,8*_695+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   _654+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _912=8*512*end_blocks
 subtotal_bytes=512*_273+(512 if _273 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in _785)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 _421=8*record_bytes;_559=8*_510;_790=len(chunks)
 split={"header_name":800*_790,"header_rest":3296*_790,
  "extra_entry":_559,"data_bits":_160,"dictionary":8*
  dict_bytes*_790 if data_mode=="dictionary"else 0,"byte_padding":
  _302,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in _785)),"end_blocks":_912,"record_padding":
  _421}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=_160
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
 checksum=_293(_390)if _390 else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":_790,
  "chunk_size":_585 or 0,"window":blocking,"per_chunk":tuple(
  _785),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":_179,"packed_bytes":
  _179//8,"metadata":{"bytes":total_bytes,"pack":_790,
  "unpack":end_blocks,"files":_790+_273,"name_bytes":len(
  name)},"lit_bits":_160,"rep_bits":_302,"exp_bits":
  split["block_padding"],"uncomp_bits":_421,"files":_790+
  _273,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":_572,
  "data_blocks_bytes":((_572+511)//512)*512 if _572 else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
_319=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def _403(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def _784(fmt,_650,_808):
 total=_650+_808+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def _201(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def _697(seq,fmt="newc",trailer=True,archive_block=512,_724=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 _585=None):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if _585:
  chunks=[seq[i:i+_585]for i in range(0,n,_585)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  name=b"x"
 elif _724=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _160=0;_302=0;_654=0;decoded=[];ok=True;_874=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 _647=();_572=0;_428=0;_212=0;subtotal_bytes=0
 def _510(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def _771(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=_510(kind)
  hdr,_vals=_403(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=_784(fmt,len(hdr),len(ename));dpad=_201(fmt,len(edata))
  total_b=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*total_b
  subtotal_bytes+=total_b;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  _771(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  hdr,vals=_403(name,data_bytes,fmt=fmt,check=check)
  npad=_784(fmt,len(hdr),len(name));dpad=_201(fmt,data_bytes)
  if ei==0:
   _647=vals;_572=data_bytes;_428=check;_212=dpad
  magic_b=6 if fmt!="binary"else 2;split["header_magic"]+=8*magic_b
  split["header_fields"]+=8*(len(hdr)-magic_b);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  _447=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=_447
  _160+=data_bits;_302+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _785.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 if extra_entry=="hardlink":
  _771("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=_403(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=_784(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  _463=(-subtotal_bytes)%archive_block
 else:
  _463=0
 split["archive_padding"]=8*_463;total=sum(split.values())
 _391=_160
 if container_mode=="data_only":
  total=_391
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);_790=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _790,"chunk_size":_585 or 0,"window":archive_block,
  "per_chunk":tuple(_785),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(_572+_212),
  "packed_bytes":_572+_212,"metadata":{"bytes":
  total_bytes,"pack":_790,"unpack":1 if trailer else 0,"files":
  _790+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":_160,"rep_bits":_302,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  _790+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":_428,"check_hex":"%08x"%_428,
  "data_bytes":_572,"data_padded_bytes":_572+_212,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":_463,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":_647,
  "header_hex":tuple("%08x"%x for x in _647),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":_785[0][5]//8 if _785 else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
_598=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
_764=b"!<arch>\n";_207=b"!<thin>\n"
def _645(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def _383(data_bytes):
 return data_bytes%2
def ar_core(seq,fmt="primary",_724="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",_585=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if _585:
  chunks=[seq[i:i+_585]for i in range(0,n,_585)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="x/"
 elif _724=="no_slash":
  member_name="identifiers"
 elif _724=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _160=0;_302=0;_654=0;decoded=[];ok=True;_874=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 _647=();_263=();_572=0;_212=0;_534=()
 _271=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def _775(_462):
  nonlocal _534,_271
  hdr,vals,renders=_645("//",len(_462),mtime=mtime,uid=uid,
   gid=gid)
  dpad=_383(len(_462));total_b=60+len(_462)+dpad
  split["extra_member"]+=8*total_b;counts["extra_member"]+=1;_534=vals
  _271=renders
 if fmt=="gnu"or _724=="long":
  _775((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=_645("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;_534=vals
  _271=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
   name_field="#1/11";_660=data_bytes+11;split["extra_member"]+=88
   dpad=_383(_660)
  elif fmt=="gnu"or _724=="long":
   name_field="/0";_660=data_bytes;dpad=_383(data_bytes)
  else:
   name_field=member_name;_660=data_bytes;dpad=_383(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=_645(name_field,_660,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   _647=vals;_263=renders;_572=data_bytes;_212=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;_160+=data_bits
  _302+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  _785.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 total=sum(split.values());_391=0 if fmt=="thin"else _160
 if container_mode=="data_only":
  total=_391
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);_790=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _790,"chunk_size":_585 or 0,"window":68,"per_chunk":tuple(
  _785),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else _572)+
  _212),"packed_bytes":(0 if fmt=="thin"else _572)+
  _212,"metadata":{"bytes":total_bytes,"pack":_790,
  "unpack":extra_n,"files":_790+extra_n,"name_bytes":len(member_name
  )},"lit_bits":_160,"rep_bits":_302,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":_790+
  extra_n,"extra_n":extra_n,"archive_blocks":_790+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":_572,"check_hex":str(
  _572).ljust(10),"data_bytes":_572,"data_padded_bytes":
  _572+_212,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":_212,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":_647,
  "header_hex":_263,"trailer_vals":_534,"trailer_hex":
  _271,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
_209=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
_150=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def _758(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def _382(value):
 return len(_758(value))
def _632(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def _551(fields):
 size=len(fields);body=_758(size)+fields;crc=_632(body)
 return crc.to_bytes(4,"little")+body,crc,size
def _151(solid=False):
 fields=(_758(1)+_758(0)+_758(1 if solid else 0))
 return _551(fields)
def _225():
 fields=(_758(5)+_758(0)+_758(0))
 return _551(fields)
def _168(name,data_bytes,_881=None):
 if _881 is None:
  _881=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,_881,32,0,2,len(name_b))
 fields=b"".join(_758(x)for x in vals)+name_b;block,crc,size=_551(fields)
 renders=tuple(tuple(_758(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",_382(size)),("type",1),(
  "header_flags",1),("data_size",_382(data_bytes)),("file_flags",
  1),("unpacked_size",_382(_881)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",_382(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def _817(seq,rar4=False,solid=False,extra_block=None,_724=
 "primary",container_mode="primary",data_mode="wlit",_585=None,
 _276=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if _585 or _276:
  size=_585 or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="x"
 elif _724=="long":
  member_name="a"*101
 elif _724=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _160=0;_302=0;_654=0;decoded=[];ok=True;_874=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 _478={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*_478[extra_block];counts["extra_member"]+=1
 first={};volumes=len(chunks)if _276 else 1;_786=7 if rar4 else 8
 _533=13 if rar4 else 8;split["signature"]+=8*_786*volumes
 split["main_header"]+=8*_533*volumes;split["end_header"]+=64*volumes
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  directory=_724=="directory";stored=0 if directory else data_bytes
  _881=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=_168(member_name,stored,
   _881)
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
  _160+=data_bits;_302+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _785.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 total=sum(split.values())
 _391=0 if _724=="directory"else _160
 if container_mode=="data_only":
  total=_391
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);_790=len(chunks);total_bytes=total//8
 main_block,main_crc,_570=_151(solid)
 _730,end_crc,_711=_225()
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _790,"chunk_size":(_585 or 4096)if(_585 or
  _276)else 0,"window":51,"per_chunk":tuple(_785),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":_790,"unpack":extra_n,
  "files":_790+extra_n,"name_bytes":len(member_name)},"lit_bits":
  _160,"rep_bits":_302,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":_790+extra_n,"extra_n"
  :extra_n,"archive_blocks":_790+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  _758(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+_790+extra_n+(2*(volumes-1)if _276 else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,_570,end_crc,_711),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,_711,end_crc),
  "trailer_hex":tuple(tuple(_758(x))for x in(5,0,0)),"magic":
  _150 if rar4 else _209,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
_235=tuple(b"MSCF")
def _930(value):
 return int(value).to_bytes(2,"little")
def _807(value):
 return int(value).to_bytes(4,"little")
def _937(seq,_272=0,reserved_area=False,_753=False,
 set_id=0,_741=0,_724="primary",container_mode="primary",
 data_mode="wlit",_585=None,_457=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585 or _457
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="x"
 elif _724=="long":
  member_name="a"*101
 elif _724=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=_724=="directory";files=len(chunks)
 folders=files if _457 else 1
 _510=12 if reserved_area else 24 if _753 else 0
 extra_n=1 if reserved_area else 2 if _753 else 0
 flags=0x0004 if reserved_area else 0x0003 if _753 else 0
 coff_files=36+_510+8*folders;_337=16+len(member_name)+1
 data_start=coff_files+_337*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_785=[];_528=[];_160=0
 _302=0;_654=0;decoded=[];ok=True;_874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  _160+=data_bits;_302+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _785.append((ei,m,"cab",data_mode,m,8*_337,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 total_blocks=sum(r["blocks"]for r in _528)
 _411=sum(r["stored"]for r in _528)
 total_bytes=data_start+_411+8*total_blocks;folder_starts=[]
 cursor=data_start
 if _457:
  for row in _528:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 _60=[r["blocks"]for r in _528]if _457 else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if _753 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else _160,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":_302}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_391=0 if directory else _160
 if container_mode=="data_only":
  total=_391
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0]
 _496=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,_741,folder_starts[0],total_blocks,_272,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(_807(total_bytes)),tuple(_807(
  coff_files)),tuple(_807(folder_starts[0])),tuple(_930(
  total_blocks)),tuple(_930(_272)),tuple(_807(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(_785)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(_807(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  _411,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,_496,_496,first["blocks"]),
  "trailer_hex":(tuple(_807(0)),tuple(_930(_496)),tuple(
  _930(_496))),"magic":_235,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":_337,
  "trailer_padded":8,"member_name":member_name,"end_magic":(_272
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  _60),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
_ARJ_ID=(0x60,0xEA)
def _856(value):
 return int(value).to_bytes(2,"little")
def _868(value):
 return int(value).to_bytes(4,"little")
def _867(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def _925(seq,method=0,_706=None,extended=False,_137=0
 ,file_comment=0,_724="primary",container_mode="primary",data_mode=
 "wlit",_585=None):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="x"
 elif _724=="long":
  member_name="a"*101
 elif _724=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 _372="identifiers.arj";directory=_724=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);_661={"volume":0x04,"chapter":0x08}.get(_706,0)
 file_flags=0x01 if _706=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if _137 else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(_372)+1+_137+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_785=[];_528=[];_160=0
 _302=0;_654=0;decoded=[];ok=True;_874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _160+=data_bits;_302+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _785.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _411=sum(r["stored"]for r in _528)
 total_bytes=main_block+files*file_block+_411+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(_372),"main_name_nul":8
  ,"main_comment":8*_137,"main_comment_nul":8,"main_crc":32,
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
  directory else _160,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":_302,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_391=0 if directory else _160
 if container_mode=="data_only":
  total=_391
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0];archive_blocks=files+2
 _634=(_856(0xEA60)+_856(30)+bytes([30,11,1,2,_661,0,
  2,0])+_868(0)+_868(0)+_868(total_bytes)+_868(0)+
  _856(0)+_856(0)+bytes([0,0]))
 assert len(_634)==34
 main_crc=_867(_634+_372.encode()+b"\x00"+b"c"*
  _137+b"\x00")
 _543=(_856(0xEA60)+_856(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+_868(0)+_868(first["stored"])+
  _868(first["stored"])+_868(_867(first["payload"]))+_856
  (0)+_856(0x20)+_856(0))
 assert len(_543)==34
 file_crc=_867(_543+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,_661,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  _867(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(_634),tuple(_372.encode()),(0,),tuple(
  _868(main_crc)),tuple(_543),tuple(member_name.encode()),(0,),
  tuple(_868(file_crc)),tuple(_856(0xEA60)+_856(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(_785),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(_868(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  _411,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,_661,file_flags),"trailer_hex":(
  tuple(_856(0xEA60)),tuple(_856(0)),tuple(_868(main_crc))),
  "magic":_ARJ_ID,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,_661,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
_523="-lh0-"
def _816(value):
 return int(value).to_bytes(2,"little")
def _871(value):
 return int(value).to_bytes(4,"little")
def _628(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def _265(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def _872(seq,method="-lh0-",level=1,_299=None,_724=
 "primary",container_mode="primary",data_mode="wlit",_585=None):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="x"
 elif _724=="long":
  member_name="a"*101
 elif _724=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=_724=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=_265(_299)
 extra_n=1 if _299 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 _100=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _528=[];_160=0;_302=0;_654=0;decoded=[];ok=True
 _874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _160+=data_bits;_302+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _785.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _411=sum(r["stored"]for r in _528)
 total_bytes=files*header_block+_411+1;has_crc=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*has_crc*files,"os_id":8*has_crc*files,"extended_size":16*has_crc*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else _160,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":_302,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_391=0 if directory else _160
 if container_mode=="data_only":
  total=_391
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0];archive_blocks=files+1
 crc16=_628(first["payload"])
 body=(method.encode()+_871(first["stored"])+_871(first["stored"]
  )+_871(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(_816(crc16)+b"U"+_816(len(extended_data)))
 assert len(body)==_100;checksum=sum(body)%256
 _660=(_816(_100)if level==2 else bytes([
  _100]))
 header_bytes=(_660+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(_100,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(_660),(checksum,),tuple(method.encode()),tuple(
  _871(first["stored"])),tuple(member_name.encode()),tuple(_816(
  crc16)),(0x55,)if level else(),tuple(_816(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(_785),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_411,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  _816(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
_465=2;_444=0x1A
def _803(value):
 return int(value).to_bytes(2,"little")
def _846(value):
 return int(value).to_bytes(4,"little")
def _664(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def _805(seq,method=2,_724="primary",container_mode="primary",
 data_mode="wlit",_585=None):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="x"
 elif _724=="long13":
  member_name="a"*13
 elif _724=="truncated":
  member_name=("a"*101)[:13]
 elif _724=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 _611=member_name[:13];nul_pad=13-len(_611)
 directory=_724=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_785=[];_528=[];_160=0
 _302=0;_654=0;decoded=[];ok=True;_874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _160+=data_bits;_302+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _785.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _411=sum(r["stored"]for r in _528)
 total_bytes=files*header_block+_411+2
 split={"marker":8*files,"method":8*files,"filename":8*len(_611)*
  files,"nul_padding":8*nul_pad*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else _160,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":_302,
  "end_marker":16}
 total=sum(split.values());_391=0 if directory else _160
 if container_mode=="data_only":
  total=_391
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0];archive_blocks=files+1
 crc16=_664(first["payload"]);field=_611.encode()+bytes(nul_pad)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+_846(first["stored"])+
  _803(0x0021)+_803(0)+_803(crc16)+_846(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,_611,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(_611),nul_pad,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(_846(first["stored"
  ])),tuple(_803(0x0021)),tuple(_803(crc16)),tuple(_846(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(_785),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_411,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,nul_pad,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(_803(crc16))),"magic":(
  0x1A,method),"namesize":len(_611),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(_611),nul_pad),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
_469=0;_844=0xFDC4A7DC
def _903(value):
 return int(value).to_bytes(2,"little")
def _921(value):
 return int(value).to_bytes(4,"little")
def _591(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def _556(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def _923(seq,method=0,_724="primary",container_mode="primary",
 data_mode="wlit",_585=None,_137=0,_278=0,
 var_dir=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="x"
 elif _724=="long13":
  member_name="a"*13
 elif _724=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 _611=member_name[:13];nul_pad=13-len(_611);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if _137 else 0)+(1 if _278 else 0)+(1 if
  var_dir else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_785=[];_528=[];_160=0
 _302=0;_654=0;decoded=[];ok=True;_874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _160+=data_bits;_302+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _785.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _411=sum(r["stored"]for r in _528)
 _510=_137+files*(_278+var_dir)
 total_bytes=archive_block_bytes+_137+files*header_block+_510\
  -_137+_411
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(_611)*files,
  "nul_padding":8*nul_pad*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  _510,"data_bits":0 if directory else _160,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":_302}
 total=sum(split.values());_391=0 if directory else _160
 _361=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 _560=tuple(k for k in split if k not in _361 and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=_391
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in _361)
  for k in _361:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in _560)
  for k in _560:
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0];archive_blocks=files+1
 crc16=_591(first["payload"]);field=_611.encode()+bytes(nul_pad)
 assert len(field)==13;first_offset=archive_block_bytes+_137;offsets=[]
 pos=first_offset
 for r in _528:
  offsets.append(pos);pos+=header_block+var_dir+_278+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=_591(first["payload"])
 crc32=_556(first["payload"])
 _52=archive_block_bytes if _137 else 0
 _103=(offsets[0]+header_block+var_dir if _278 else
  0)
 next_offset=offsets[1]if files>1 else 0
 _277=(_921(_844)+_921(first_offset)+_921(0)+
  bytes([2,10])+_921(_52)+_903(_137)+
  bytes(12)+bytes(2))
 assert len(_277)==34
 _447=(_921(_844)+_921(next_offset)+_921(offsets[0
  ])+_903(0x0021)+_903(0)+_903(crc16)+_921(first["stored"
  ])+_921(first["stored"])+bytes([2,10,deleted,0])+_921(
  _103)+_903(_278)+field+bytes([var_dir,0])+
  _921(crc32)+bytes(1))
 assert len(_447)==header_block;header_bytes=_277+_447
 checksum=crc16
 header_vals=(_844,first_offset,0,2,10,_52,
  _137,12,_844,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,_103,
  _278,_611,var_dir,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(_611),nul_pad,13,method)
 header_hex=(tuple(_921(_844)),tuple(_921(first_offset)),
  tuple(_921(0)),(2,),(10,),tuple(_921(_52)),
  tuple(_903(_137)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (_921(_844)),tuple(_921(next_offset)),tuple(_921(
  offsets[0])),tuple(_903(0x0021)),tuple(_903(0)),tuple(_903(
  crc16)),tuple(_921(first["stored"])),tuple(_921(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(_921(_103)),tuple(
  _903(_278)),tuple(field),(var_dir,),(0,),tuple(_921(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(_785),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_411,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,nul_pad,files)
  ,"trailer_hex":((0,),tuple(field),tuple(_903(crc16))),"magic":(
  _844,),"namesize":len(_611),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(_611),nul_pad),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
_607=b"PACK"
def _926(value):
 return int(value).to_bytes(4,"little")
def _950(seq,_724="primary",container_mode="primary",data_mode=
 "wlit",_585=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="x"
 elif _724=="long56":
  member_name="a"*56
 elif _724=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 _611=member_name[:56];nul_pad=56-len(_611);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _528=[];_160=0;_302=0;_654=0;decoded=[];ok=True
 _874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _160+=data_bits;_302+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _785.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _411=sum(r["stored"]for r in _528);_510=0
 total_bytes=archive_block_bytes+_411+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(_611)*files,"nul_padding":8*nul_pad*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  _160,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":_302}
 total=sum(split.values());_391=_160
 _361=("magic","directory_offset","directory_length")
 _560=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=_391
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in _361)
  for k in _361:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _560)
  for k in _560:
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
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0];archive_blocks=files+1
 field=_611.encode()+bytes(nul_pad);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in _528:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in _528:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 _277=(_607+_926(dir_offset)+_926(dir_length))
 assert len(_277)==12
 _447=(field+_926(offsets[0])+_926(first["stored"]))
 assert len(_447)==header_block;header_bytes=_277+_447
 header_vals=("PACK",dir_offset,dir_length,_611,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _611),nul_pad,56,0,layout,data_mode)
 header_hex=(tuple(_607),tuple(_926(dir_offset)),tuple(_926
  (dir_length)),tuple(field),tuple(_926(offsets[0])),tuple(_926(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(_785),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_411,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  _611),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(_611),nul_pad),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
_646=b"PWAD"
def _908(value):
 return int(value).to_bytes(4,"little")
def _922(seq,_724="primary",_525="primary",container_mode=
 "primary",data_mode="wlit",_585=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="X"
 elif _724=="lower":
  member_name="identifi"
 elif _724=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 _611=member_name[:8];nul_pad=8-len(_611)
 magic=b"IWAD"if _525=="iwad"else _646;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _528=[];_160=0;_302=0;_654=0;decoded=[];ok=True
 _874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _160+=data_bits;_302+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _785.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _411=sum(r["stored"]for r in _528);_510=0
 total_bytes=archive_block_bytes+_411+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(_611)*files,"nul_padding":8*
  nul_pad*files,"extra_entry":0,"data_bits":_160,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  _302}
 total=sum(split.values());_391=_160
 _361=("magic","numlumps","infotableofs")
 _560=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=_391
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _361)
  for k in _361:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _560)
  for k in _560:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0];archive_blocks=files+1
 field=_611.encode()+bytes(nul_pad);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in _528:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in _528:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 _277=(magic+_908(files)+_908(dir_offset))
 assert len(_277)==12
 _447=(_908(offsets[0])+_908(first["stored"])+field)
 assert len(_447)==header_block;header_bytes=_277+_447
 header_vals=(magic.decode(),files,dir_offset,_611,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _611),nul_pad,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(_908(files)),tuple(_908(
  dir_offset)),tuple(_908(offsets[0])),tuple(_908(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(_785),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_411,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(_611),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _611),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_196=b"KenSilverman"
def _906(value):
 return int(value).to_bytes(4,"little")
def _852(seq,_724="primary",_905="primary",container_mode=
 "primary",data_mode="wlit",_585=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="X.DAT"
 elif _724=="lower":
  member_name="identifi.dat"
 elif _724=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 _611=member_name[:12];nul_pad=12-len(_611)
 signature=b"kensilverman"if _905=="lower_sig"else _196;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _528=[];_160=0;_302=0;_654=0;decoded=[];ok=True
 _874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _160+=data_bits;_302+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _785.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _411=sum(r["stored"]for r in _528);_510=0
 total_bytes=archive_block_bytes+_411+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(_611)*files
  ,"nul_padding":8*nul_pad*files,"size":32*files,"extra_entry":0,
  "data_bits":_160,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":_302}
 total=sum(split.values());_391=_160
 _361=("signature","numfiles");_560=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=_391
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _361)
  for k in _361:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _560)
  for k in _560:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0];archive_blocks=files+1
 field=_611.encode()+bytes(nul_pad);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in _528:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in _528:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 _277=(signature+_906(files));assert len(_277)==16
 _447=(field+_906(first["stored"]));assert len(_447)==header_block
 header_bytes=_277+_447
 header_vals=(signature.decode(),files,dir_offset,_611,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _611),nul_pad,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(_906(files)),tuple(_906(
  dir_offset)),tuple(field),tuple(_906(first["stored"])),tuple(
  _906(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(_785),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_411,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(_611),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _611),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_195=b"DHF"
def _876(value):
 return int(value).to_bytes(4,"little")
def _940(seq,_724="primary",_905="primary",container_mode=
 "primary",data_mode="wlit",_585=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 size=_585
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _724=="short":
  member_name="X.DAT"
 elif _724=="lower":
  member_name="identifiers.d"
 elif _724=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 _611=member_name[:13];nul_pad=13-len(_611)
 signature=b"dhf"if _905=="lower_sig"else _195;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_785=[]
 _528=[];_160=0;_302=0;_654=0;decoded=[];ok=True
 _874=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_792=(data_bits+7)//8;data_bytes=dict_bytes+_792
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
  _528.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _160+=data_bits;_302+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _785.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
   elements.append((len(elements)+1,ei,"literal",_874+t+1,1,(x,index[
    x]),charge,_654))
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
  _874+=m
 _411=sum(r["stored"]for r in _528);_510=0
 total_bytes=archive_block_bytes+_411+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(_611)*files
  ,"nul_padding":8*nul_pad*files,"size":32*files,"extra_entry":0,
  "data_bits":_160,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":_302}
 total=sum(split.values());_391=_160
 _361=("signature","numfiles");_560=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=_391
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _361)
  for k in _361:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _560)
  for k in _560:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-_391
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=_528[0];archive_blocks=files+1
 field=_611.encode()+bytes(nul_pad);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in _528:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in _528:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 _277=(signature+_876(files));assert len(_277)==7
 _447=(field+_876(first["stored"]));assert len(_447)==header_block
 header_bytes=_277+_447
 header_vals=(signature.decode(),files,dir_offset,_611,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _611),nul_pad,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(_876(files)),tuple(_876(
  dir_offset)),tuple(field),tuple(_876(first["stored"])),tuple(
  _876(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _391,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(_785),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_411,"packed_bytes":_411,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_160,"rep_bits":
  _302,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_411,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(_611),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _611),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_515=b"(This file must be converted with BinHex 4.0)"
_287=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(_287)==64;assert len(_515)==45
def _542(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def _143(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def _336(data):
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
def _549(data,_831):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif _831 and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def _911(seq,_487="primary",line_mode="lf",wrap=64,_724=
 "primary",_722="primary",_300="empty",_900="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if _724=="short":
  member_name="X.DAT"
 elif _724=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 _791="BINA"if _722=="bina_muse"else"TEXT"
 creator="MUSE"if _722=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 _853=payload if _300=="copy"else b"";name_bytes=member_name.encode()
 _526=(bytes([len(name_bytes)])+name_bytes+bytes([0])+_791.
  encode()+creator.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(_853).to_bytes(4,"big"))
 _623=_542(_526);_815=_542(payload)
 _355=_542(_853);header=_526+_623.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+_815.to_bytes(2,"big")+_853+_355.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=_526+payload+_853
 else:
  binary=(header+payload+_815.to_bytes(2,"big")+_853+_355
   .to_bytes(2,"big"))
 _360=len(binary)
 if _900=="run":
  rle,escaped=_336(binary)
 else:
  rle,escaped=_143(binary)
 _702=len(rle);encoded_chars=(8*_702+5)//6
 _928=encoded_chars*6-8*_702
 acc=int.from_bytes(rle,"big")<<_928 if _702 else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(_287[(acc>>shift)&63])
 encoded="".join(chars).encode();assert len(encoded)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[encoded[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 _631=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=_515
 if _487 in("no_banner","banner_excluded"):
  _416=b"";_520=0;_220=0
 elif _487=="banner_no_lf":
  _416=banner;_520=8*len(banner);_220=0
 else:
  _416=banner+eol;_520=8*len(banner);_220=8*len(eol)
 if _487=="colons_lfs_excluded":
  text=banner+encoded
  split={"banner":_520,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(_416+b":"+body+b":"+eol)
  split={"banner":_520,"banner_lf":_220,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*_631,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if _487 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if _487=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif _487=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if _487!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=encoded:
   ok=False
  rev={c:i for i,c in enumerate(_287)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if _928 and value&((1<<_928)-1):
   ok=False
  _929=(value>>_928).to_bytes(_702,"big")if _702 else b""
  if _929!=rle:
   ok=False
  _442=_549(_929,_900=="run")
  if _442!=binary:
   ok=False
  if container_mode=="no_header":
   fork=_442[:data_bytes]if _442 else b""
   rest=_442[data_bytes:]if _442 else b""
   if len(rest)!=4+len(_853):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=_815:
    ok=False
   elif rest[2:2+len(_853)]!=_853:
    ok=False
   elif int.from_bytes(rest[2+len(_853):],"big")!=_355:
    ok=False
  elif container_mode=="no_crcs":
   fork=_442[len(_526):len(_526)+data_bytes]if _442 else b""
   if _442[:len(_526)]!=_526:
    ok=False
  else:
   if _442[:len(header)]!=header:
    ok=False
   fork=_442[len(header):len(header)+data_bytes]if _442 else b""
   tail=_442[len(header)+data_bytes:]if _442 else b""
   if len(tail)!=4+len(_853):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=_815:
    ok=False
   elif tail[2:2+len(_853)]!=_853:
    ok=False
   elif int.from_bytes(tail[2+len(_853):],"big")!=_355:
    ok=False
   if _542(_526)!=_623:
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
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(_515.decode(),member_name,0,_791,creator,0,
  data_bytes,len(_853),_623,_815,_355,_360,
  _702,escaped,encoded_chars,_631,_928,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(_791.encode()),tuple(creator.
  encode()),tuple(_623.to_bytes(2,"big")),tuple(_815.to_bytes(2
  ,"big")),tuple(_355.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(_853)),("encoded_chars",encoded_chars),("lines"
  ,_631))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":_785,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_702,"packed_bytes":_702,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":_522,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":_360,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":_360,"archive_pad_bytes":_928,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(_623,_815,
  _355,escaped),"trailer_hex":(tuple(_623.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(_515.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  _631,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":encoded}
def _90(data,_718):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if _718=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def _105(chars,_718):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if _718=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def _920(seq,_716="644",_724="primary",line_mode="lf",
 _718="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if _724=="short":
  member_name="X.DAT"
 elif _724=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=_716;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 _498=f"begin {perm} {member_name}";_480=_498.encode()+eol
 _683=b"`"if _718=="backtick"else b" ";zero_line=_683+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 _614=len(chunks);_292=[];_678=0;space_count=0;_656=[]
 for chunk in chunks:
  enc,pad,spaces=_90(chunk,_718);_678+=pad
  space_count+=spaces;_292.append(enc)
  if container_mode=="length_excluded":
   _656.append(enc)
  else:
   _656.append(bytes([32+len(chunk)])+enc)
 encoded=b"".join(_292);encoded_chars=len(encoded)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 _833=container_mode in("no_header_end","header_end_excluded")
 _609=b""if _833 else _480;_615=b""if _833 else end_line
 body=b"".join(line+eol for line in _656)
 text=_609+body+zero_line+_615
 split={"header":0 if _833 else 8*len(_498),"header_lf":0 if
  _833 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*_614,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*_614,"zero_line":8*len(zero_line),
  "end_line":0 if _833 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  _357=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=_683:
    length=raw[0]-32;enc_len=4*((length+2)//3)
    _586=_105(raw[1:1+enc_len],_718)
    if _586 is None or length<1:
     ok=False
     break
    parts.append(_586[:length]);raw=raw[1+enc_len:]
   if raw!=_683:
    ok=False
   _357=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=_683:
    ok=False;_157=lines
   else:
    _157=lines[:-1]
   if len(_157)!=_614:
    ok=False
   parts=[]
   for line in _157:
    if container_mode=="length_excluded":
     _586=_105(line,_718)
     if _586 is None:
      ok=False;_586=b""
     parts.append(_586)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     _586=_105(line[1:],_718)
     if _586 is None:
      ok=False;_586=b""
     parts.append(_586[:length])
   _357=b"".join(parts)
   if container_mode=="length_excluded":
    _357=_357[:data_bytes]
  if _357!=payload:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"uue",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,int(perm),_718,chunk_size,
  data_bytes,_614,len(_480),encoded_chars,_678,byte_pad
  ,len(text),_614,_614,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(_498.encode()),tuple(_683),tuple(b"end"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("chunks",
  _614),("encoded_chars",encoded_chars),("length_chars",_614)
  ,("text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":_785,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_678,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_678,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_678,"archive_pad_bytes":_678,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_614,encoded_chars,_678,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"crc32":0,
  "archive_block_bytes":len(_480)+len(zero_line)+len(end_line),
  "dir_offset":len(_480),"dir_length":_614,"offsets":(len(
  _480),),"header_bytes":_480,"uue_text":text,"uue_data":
  payload,"uue_encoded":encoded}
_378=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def _104(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];_511=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    _511+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(_378[group])
 return bytes(out),pad,_511
def _96(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in _378:
    group=_378.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def _873(seq,_716="644",_724="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if _724=="short":
  member_name="X.DAT"
 elif _724=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=_716;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 _498=f"begin {perm} {member_name}";_480=_498.encode()+eol
 _683=b" "if alphabet_mode=="uue"else b"+";zero_line=_683+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 _614=len(chunks);_292=[];_678=0;zero_count=0;_656=[]
 for chunk in chunks:
  enc,pad,zeros=_104(chunk,alphabet_mode);_678+=pad
  zero_count+=zeros;_292.append(enc)
  if container_mode=="length_excluded":
   _656.append(enc)
  else:
   if alphabet_mode=="uue":
    _494=bytes([32+len(chunk)])
   else:
    _494=_378[len(chunk):len(chunk)+1]
   _656.append(_494+enc)
 encoded=b"".join(_292);encoded_chars=len(encoded)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 _833=container_mode in("no_header_end","header_end_excluded")
 _609=b""if _833 else _480;_615=b""if _833 else end_line
 body=b"".join(line+eol for line in _656)
 text=_609+body+zero_line+_615
 split={"header":0 if _833 else 8*len(_498),"header_lf":0 if
  _833 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*_614,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*_614,"zero_line":8*len(zero_line),
  "end_line":0 if _833 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  _357=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=_683:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in _378:
     length=_378.index(raw[0])
    else:
     length= -1
    enc_len=4*((length+2)//3)
    _586=_96(raw[1:1+enc_len],alphabet_mode)
    if _586 is None or length<1:
     ok=False
     break
    parts.append(_586[:length]);raw=raw[1+enc_len:]
   if raw!=_683:
    ok=False
   _357=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=_683:
    ok=False;_157=lines
   else:
    _157=lines[:-1]
   if len(_157)!=_614:
    ok=False
   parts=[]
   for line in _157:
    if container_mode=="length_excluded":
     _586=_96(line,alphabet_mode)
     if _586 is None:
      ok=False;_586=b""
     parts.append(_586)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in _378:
      length=_378.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     _586=_96(line[1:],alphabet_mode)
     if _586 is None:
      ok=False;_586=b""
     parts.append(_586[:length])
   _357=b"".join(parts)
   if container_mode=="length_excluded":
    _357=_357[:data_bytes]
  if _357!=payload:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"xxe",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,_614,len(_480),encoded_chars,_678,byte_pad
  ,len(text),_614,_614,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(_498.encode()),tuple(_683),tuple(b"end"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("chunks",
  _614),("encoded_chars",encoded_chars),("length_chars",_614)
  ,("text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":_785,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_678,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_678,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_678,"archive_pad_bytes":_678,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_614,encoded_chars,_678,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"crc32":0,
  "archive_block_bytes":len(_480)+len(zero_line)+len(end_line),
  "dir_offset":len(_480),"dir_length":_614,"offsets":(len(
  _480),),"header_bytes":_480,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":encoded,"xxe_alphabet":_378}
def _402(payload,line_size,_524,container_mode):
 _878={0,10,13,61}
 if _524=="tab":
  _878=_878|{9}
 emitted=bytearray();_762=0;escapes=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;_829=len(emitted)%line_size==0
  _539=(_829 and c in(32,46)and _524!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);_762+=1
  elif c in _878 or _539:
   emitted.append(61);emitted.append((c+64)%256);escapes+=1
   if _539 and c not in _878:
    line_start_escapes+=1
  else:
   emitted.append(c);_762+=1
 return(bytes(emitted),_762,escapes,line_start_escapes)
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
def _714(seq,line_size=128,_724="primary",line_mode="crlf",
 _524="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=_397(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,_669(v))if v else 0
 if _724=="short":
  member_name="X.DAT"
 elif _724=="lower":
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
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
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
  _498=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  _498=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 _417=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  _417+=f" pcrc32={crc32:08x}"
 _480=_498.encode()+eol;_473=_417.encode()+eol
 emitted,_762,escapes,line_start_escapes=_402(payload,
  line_size,_524,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"unescaped_bytes":8*_762,
  "escape_introducers":8*(escapes-line_start_escapes),"escaped_bytes":8*(
  escapes-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*_731,"footer":0 if _833 else 8
  *len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   if f"size={data_bytes}"not in _498:
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   if f"crc32={crc32:08x}"not in _417:
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;_681=len(emitted)
   while _681>0:
    take=min(line_size,_681);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);_681-=take
   if pos!=len(raw):
    ok=False
   _320=b"".join(parts)
  elif not eol:
   _320=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _320=b"".join(rows)
  if _320!=emitted:
   ok=False
  _357=_45(_320,container_mode)
  if _357 is None:
   ok=False;_357=b""
  if _357!=payload:
   ok=False
  if binascii.crc32(_357)&0xFFFFFFFF!=crc32:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"yenc",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,_524,line_size,
  data_bytes,_731,len(_480),len(emitted),escapes,byte_pad,len
  (text),_762,_731,len(emitted),len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"=yend"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("emitted_bytes",len(emitted)),("escape_count",escapes),(
  "text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*escapes,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+escapes,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+escapes,"archive_pad_bytes":escapes,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(emitted),escapes,
  line_start_escapes),"trailer_hex":(tuple(_473),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(_480),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(_480),
  "main_block":len(_480),"file_block":len(_480),"crc32":
  crc32,"archive_block_bytes":len(_480)+len(_473),
  "dir_offset":len(_480),"dir_length":_731,"offsets":(len(
  _480),),"header_bytes":_480,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
_910=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
_897=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def _183(payload,alphabet_mode,_335,container_mode):
 alphabet=_897 if alphabet_mode=="urlsafe"else _910;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 _576=len(chars);_575=(-_576)%4
 if _335=="none"or container_mode=="padding_excluded":
  _767=0
 else:
  _767=_575
 encoded=("".join(chars)+"="*_767).encode()
 return encoded,_576,_767
def _23(encoded,alphabet_mode):
 alphabet=_897 if alphabet_mode=="urlsafe"else _910
 try:
  text=encoded.decode("ascii")
 except Exception:
  return None
 _904=text.rstrip("=");_767=len(text)-len(_904)
 if _767>2 or"="in _904:
  return None
 if _767 and len(text)%4:
  return None
 if len(_904)%4==1:
  return None
 if any(c not in alphabet for c in _904):
  return None
 padded=_904+"="*((-len(_904))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def _475(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,_767=_183(payload,alphabet_mode,
  _335,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"encoded_data_chars":8*_576,
  "padding_chars":8*_767,"encoded_line_crlfs":8*len(eol)*_731,
  "footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_23(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"base64",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,len(encoded),len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("padding_count",_767),(
  "text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"base64_text":text,"base64_data":payload,"base64_encoded":
  encoded}
_882=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
_938=("0123456789ABCDEFGHIJKLMNOPQRSTUV");_713={0:0,1:2,2:4,3:5,4:7,5:8}
_914={0:0,2:6,4:4,5:3,7:1}
def _186(payload,alphabet_mode,_335,container_mode):
 alphabet=_938 if alphabet_mode=="hex"else _882;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=_713[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 _576=len(chars);_575=(-_576)%8
 if _335=="none"or container_mode=="padding_excluded":
  _767=0
 else:
  _767=_575
 encoded=("".join(chars)+"="*_767).encode()
 return encoded,_576,_767
def _21(encoded,alphabet_mode):
 alphabet=_938 if alphabet_mode=="hex"else _882
 try:
  text=encoded.decode("ascii").upper()
 except Exception:
  return None
 _904=text.rstrip("=");_767=len(text)-len(_904)
 if"="in _904:
  return None
 rem=len(_904)%8
 if rem not in _914:
  return None
 if _767 and(len(text)%8 or _767!=_914[rem]):
  return None
 if any(c not in alphabet for c in _904):
  return None
 padded=_904+"="*((-len(_904))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def _453(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,_767=_186(payload,alphabet_mode,
  _335,container_mode)
 if label_mode=="lower_encoded":
  encoded=encoded.lower()
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"encoded_data_chars":8*_576,
  "padding_chars":8*_767,"encoded_line_crlfs":8*len(eol)*_731,
  "footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_21(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"base32",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,len(encoded),len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("padding_count",_767),(
  "text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"base32_text":text,"base32_data":payload,"base32_encoded":
  encoded}
_B16="0123456789ABCDEF";_657="0123456789abcdef"
def _200(payload,alphabet_mode,_335,container_mode):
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
def _29(encoded,alphabet_mode):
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
 alphabet=_657 if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def _518(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,_767=_200(payload,alphabet_mode,
  _335,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"encoded_data_chars":8*_576,
  "padding_chars":8*_767,"encoded_line_crlfs":8*len(eol)*_731,
  "footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_29(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"base16",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,len(encoded),len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("padding_count",_767),(
  "text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"base16_text":text,"base16_data":payload,"base16_encoded":
  encoded}
def _184(payload,alphabet_mode):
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
def _204(payload,alphabet_mode,_335,container_mode):
 groups=_184(payload,alphabet_mode)
 if alphabet_mode=="space":
  encoded=b" ".join(groups)
 else:
  encoded=b"".join(groups)
 return encoded,len(encoded),0
def _27(encoded,alphabet_mode):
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
   if _184(raw,"primary")[0].decode()!=group:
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
def _452(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  _498="<~";_417="~>"
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,_767=_204(payload,alphabet_mode,
  _335,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"encoded_data_chars":8*_576,
  "padding_chars":8*_767,"encoded_line_crlfs":8*len(eol)*_731,
  "footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_27(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"base85",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,len(encoded),len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("padding_count",_767),(
  "text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"base85_text":text,"base85_data":payload,"base85_encoded":
  encoded}
_806=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
_434=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
_422=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def _124(alphabet_mode):
 if alphabet_mode=="flickr":
  return _434
 if alphabet_mode=="ripple":
  return _422
 return _806
def _244(payload,alphabet_mode,_335,container_mode):
 alpha=_124(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 _424="".join(reversed(digits));encoded=alpha[0]*zeros+_424
 if alphabet_mode=="space":
  groups=[encoded[i:i+8]for i in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw)-zeros,zeros
def _16(encoded,alphabet_mode):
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
 alpha=_124(alphabet_mode)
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
def _439(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,_767=_244(payload,alphabet_mode,
  _335,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"encoded_data_chars":8*_576,
  "padding_chars":8*_767,"encoded_line_crlfs":8*len(eol)*_731,
  "footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_16(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"base58",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,len(encoded),len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("padding_count",_767),(
  "text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"base58_text":text,"base58_data":payload,"base58_encoded":
  encoded}
_363=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
_569=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
_579=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def _110(alphabet_mode):
 if alphabet_mode=="upper":
  return _569
 if alphabet_mode=="lower":
  return _579
 return _363
def _189(payload,alphabet_mode,_335,container_mode):
 alpha=_110(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 _424="".join(reversed(digits));encoded=alpha[0]*zeros+_424
 if alphabet_mode=="space":
  groups=[encoded[i:i+8]for i in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw)-zeros,zeros
def _20(encoded,alphabet_mode):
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
 alpha=_110(alphabet_mode)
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
def _488(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,_767=_189(payload,alphabet_mode,
  _335,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"encoded_data_chars":8*_576,
  "padding_chars":8*_767,"encoded_line_crlfs":8*len(eol)*_731,
  "footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_20(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"base62",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,len(encoded),len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("padding_count",_767),(
  "text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"base62_text":text,"base62_data":payload,"base62_encoded":
  encoded}
_532=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def _243(payload,alphabet_mode,_335,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(_532[d]for d in digits);i+=2
 _537=len(chars);_346=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(_532[d]for d in digits);_346=2
 encoded="".join(chars)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
  if groups:
   _537+=len(groups)-1
 raw=encoded.encode()
 return raw,_537,_346
def _24(encoded,alphabet_mode):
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
 if any(c not in _532 for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[_532.index(c)for c in text];raw=bytearray()
 _825=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,_825,3):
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
def _464(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,_767=_243(payload,alphabet_mode,
  _335,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"full_pair_chars":8*_576,
  "final_single_byte_chars":8*_767,"encoded_line_crlfs":8*len(eol)*
  _731,"footer":0 if _833 else 8*len(_417),"footer_crlf":
  0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_24(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"base45",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,encoded.count(b" "),len(_473),len
  (_473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("final_single_byte_chars",
  _767),("space_chars",encoded.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"base45_text":text,"space_chars":encoded.count(b" "),
  "base45_data":payload,"base45_encoded":encoded}
_617=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def _441(payload,alphabet_mode,_335,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 _767=(-len(data))%4;padded=data+bytes(_767);chars=[]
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
  chars.extend(_617[d]for d in digits)
 encoded="".join(chars)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw),_767
def _66(encoded,alphabet_mode):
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
 if any(c not in _617 for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[_617.index(c)for c in text];raw=bytearray()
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
def _820(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,_767=_441(payload,alphabet_mode,
  _335,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"encoded_chars":8*_576,
  "encoded_line_crlfs":8*len(eol)*_731,"footer":0 if _833 else 8
  *len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_66(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)<_625:
   ok=False
  if any(_357[_625:]):
   ok=False
  _357=_357[:_625]
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"z85",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,encoded.count(b" "),len(_473),len
  (_473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("zero_pad_bytes",_767),
  ("space_chars",encoded.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"z85_text":text,"space_chars":encoded.count(b" "),
  "z85_data":payload,"z85_encoded":encoded}
_282=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def _296(mode):
 if mode=="rev_alpha":
  return _282[::-1]
 return _282
def _73(data,mode):
 alpha=_296(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def _227(payload,alphabet_mode,_335,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 encoded,stats=_73(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw),stats
def _19(encoded,alphabet_mode):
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
 alpha=_296(alphabet_mode)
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
 back=bytes(raw);again,_stats=_73(back,alphabet_mode)
 if again!=text:
  return None
 return back
def _513(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats=_227(payload,alphabet_mode,
  _335,container_mode)
 (chunk13,chunk14,pair_count,final_n,final_b,_767)=stats
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=b"".join(line+eol for line in lines)
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"encoded_chars":8*_576,
  "encoded_line_crlfs":8*len(eol)*_731,"footer":0 if _833 else 8
  *len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  if not eol:
   _375=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_731:
    ok=False
   _375=b"".join(rows)
  if _375!=encoded:
   ok=False
  _357=_19(_375,alphabet_mode)
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"base91",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),len(encoded),_767,byte_pad,
  len(text),_576,_731,encoded.count(b" "),len(_473),len
  (_473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",len(encoded)),("final_flush_chars",
  _767),("space_chars",encoded.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",chunk13),("chunk14_count",chunk14),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,len(encoded),_767,_576)
  ,"trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"base91_text":text,"space_chars":encoded.count(b" "),
  "base91_data":payload,"base91_encoded":encoded}
def _437(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=_437(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def _701(data,i,cur,limit,mode):
 b=data[i];ln=_437(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def _211(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=_701(data,i,len(cur),limit,mode)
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
def _589(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _211(data,alphabet_mode,line_size,eol)
def _156(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(_737):
   return None
  _821=[]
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
   _821.append(content)
 else:
  _821=[];pos=0
  for j,ln in enumerate(_737):
   content=body[pos:pos+ln]
   if len(content)!=ln:
    return None
   pos+=ln
   if j<len(_737)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if content[-1:]in(b" ",b"\t"):
    return None
   _821.append(content)
  if pos!=len(body):
   return None
 if[len(c)for c in _821]!=_737:
  return None
 text=b"".join(_821)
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
 back=bytes(out);again,_c,_s,_l=_211(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qp_core(seq,line_size=76,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_589(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"literal_chars":8*_733,"escaped_triplets"
  :24*_757,"literal_space_tab":8*_512,"escaped_space_tab":24*
  _499,"soft_breaks":8*_767,"soft_break_crlfs":8*len(eol)*
  _767,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _833
  else 8*len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_156(_375,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"qp",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("soft_breaks",_767),(
  "literal_space_tab",_512),("text_bytes",len(text)),(
  "literal_count",_733),("escaped_count",_757),(
  "escaped_space_tab",_499),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"qp_text":text,"space_chars":_512,"qp_data":payload,
  "qp_encoded":encoded}
_659=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
_865=set(b"!$&'()*+,;=")
def _325(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in _659:
  return True
 if mode=="subdelims"and byte in _865:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def _662(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if _325(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def _182(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=_662(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 _767=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],_767,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def _445(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _182(data,alphabet_mode,line_size,eol)
def _126(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(_737):
   return None
  _821=rows
 else:
  _821=[];pos=0
  for ln in _737:
   content=body[pos:pos+ln]
   if len(content)!=ln:
    return None
   pos+=ln;_821.append(content)
  if pos!=len(body):
   return None
 if[len(c)for c in _821]!=_737:
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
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
  elif _325(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=_182(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _828(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_445(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"literal_chars":8*_733,"percent_triplets"
  :24*_757,"line_crlfs":8*len(eol)*_767,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if _833 else 8*len(_417),
  "footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_126(_375,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1)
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"pct",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "space_count",_512),("text_bytes",len(text)),("literal_count",
  _733),("escaped_count",_757),("plus_count",_499),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"pct_text":text,"space_chars":_512,"pct_data":
  payload,"pct_encoded":encoded}
def _342(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def _400(data,mode):
 offset=_342(mode)
 return"".join(chr(offset+byte)for byte in data)
def _224(data,mode):
 mapped=_400(data,mode)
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
def _112(data,mode,line_size,eol):
 raw=_224(data,mode);mapped=_400(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);_845=len(mapped)-basic
 hyphens=raw.count(b"-");_364=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,_845,hyphens,_364,_767,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def _409(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _112(data,alphabet_mode,line_size,eol)
def _89(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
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
 offset=_342(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=_112(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _675(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_409(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"punycode_body_chars":8*(_576-
  _512),"delimiter_hyphens":8*_512,"line_crlfs":8*len(eol)*
  _767,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _833
  else 8*len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_89(_375,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"puny",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "delimiter_hyphens",_512),("text_bytes",len(text)),(
  "basic_count",_733),("nonbasic_count",_757),(
  "first_hyphen_pos",_499),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"puny_text":text,"hyphen_chars":_512,"puny_data":
  payload,"puny_encoded":encoded}
def _384(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def _349(data,mode):
 offset=_384(mode)
 return"".join(chr(offset+byte)for byte in data)
_UTF7_D=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def _310(ch,mode):
 if mode=="optional":
  return ch in _UTF7_D
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def _408(mapped):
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
def _232(data,mode):
 mapped=_349(data,mode)
 if mode=="optional":
  return _408(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def _587(raw,mode):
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
def _127(data,mode,line_size,eol):
 raw=_232(data,mode);mapped=_349(data,mode)
 direct=sum(1 for ch in mapped if _310(ch,mode));shifted=len(mapped)-direct
 starts,terms=_587(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,shifted,len(starts),starts[0]if starts else-1,_767,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def _356(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _127(data,alphabet_mode,line_size,eol)
def _93(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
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
 offset=_384(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=_127(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _721(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_356(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"utf7_body_chars":8*(_576-_512-
  _636),"shift_starts":8*_512,"shift_terminators":8*
  _636,"line_crlfs":8*len(eol)*_767,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _833 else 8*len(_417),
  "footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_93(_375,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"utf7",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "shift_starts",_512),("text_bytes",len(text)),("direct_count",
  _733),("shifted_count",_757),("first_shift_pos",_499),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",_636),("shift_start_positions",_685),(
  "shift_terminator_positions",_870))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"utf7_text":text,"shift_chars":_512,"utf7_data":
  payload,"utf7_encoded":encoded}
def _407(mode):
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
def _231(data,mode):
 return"".join(_410(byte,mode)for byte in data).encode("ascii")
def _583(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;_710=0;i=0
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
    _710+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 _719=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-_719-u_count-_710
 return(_719,u_count,esc,first,_710,tuple(dist),other)
def _122(data,mode,line_size,eol):
 raw=_231(data,mode)
 (_719,u_count,esc,first,_710,dist,other)=_583(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_719,u_count,esc,first,_767,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_710,
  dist,other)
 return body,encoded_chars,stats,lines
def _374(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _122(data,alphabet_mode,line_size,eol)
def _102(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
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
 back=bytes(out);again,_c,_s,_l=_122(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _801(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_374(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"backslash_chars":8*_733,"u_chars":8*
  _757,"hex_digit_chars":8*_636,"other_body_chars":8*_870,
  "line_crlfs":8*len(eol)*_767,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_102(_375,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"uesc",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("backslash_count"
  ,_733),("u_count",_757),("first_escape_pos",_499),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_636),("hex_digit_distribution",_685),(
  "other_body_chars",_870))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"uesc_text":text,"escape_chars":_512,"uesc_data":
  payload,"uesc_encoded":encoded}
def _370(byte,mode):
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
def _194(data,mode):
 return"".join(_370(byte,mode)for byte in data).encode("ascii")
def _279(mode):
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
def _621(raw,mode):
 dist=[0]*16;ent=0;first= -1;_710=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=_279(mode);i=0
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
     _710+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-_710-semi
 return(amp,hash_count,ent,first,_710,tuple(dist),other,x_count,semi
  )
def _125(data,mode,line_size,eol):
 raw=_194(data,mode)
 (amp,hash_count,ent,first,_710,dist,other,x_count,semi)=_621(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,_767,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_710,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def _338(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _125(data,alphabet_mode,line_size,eol)
def _107(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_279(mode)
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
 back=bytes(out);again,_c,_s,_l=_125(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _688(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_338(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,x_count,
  _596)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"ampersand_chars":8*_733,"hash_chars":8*
  _757,"x_chars":8*x_count,"hex_digit_chars":8*_636,
  "semicolon_chars":8*_596,"other_body_chars":8*_870,
  "line_crlfs":8*len(eol)*_767,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_107(_375,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"hent",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "entity_count",_512),("text_bytes",len(text)),("ampersand_count"
  ,_733),("hash_count",_757),("first_entity_pos",_499),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_636),("hex_digit_distribution",_685),(
  "other_body_chars",_870),("x_count",x_count),("semicolon_count",
  _596),("body_chars",_576))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"hent_text":text,"entity_chars":_512,"hent_data":
  payload,"hent_encoded":encoded}
def _443(byte,mode):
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
def _254(data,mode):
 return"".join(_443(byte,mode)for byte in data).encode("ascii")
def _386(mode):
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
def _780(raw,mode):
 dist=[0]*16;ent=0;first= -1;_710=0;_719=0;leading=0;space=0
 pat=_386(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_719+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));leading+=lead
   for c in digits:
    _710+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_719-_710-space
 return(_719,leading,ent,first,_710,tuple(dist),other,space,
  _710-leading)
def _181(data,mode,line_size,eol):
 raw=_254(data,mode)
 (_719,leading,ent,first,_710,dist,other,space,_857)=_780(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_719,leading,ent,first,_767,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_710,
  dist,other,space,_857)
 return body,encoded_chars,stats,lines
def _502(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _181(data,alphabet_mode,line_size,eol)
def _111(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_386(mode)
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
 back=bytes(out);again,_c,_s,_l=_181(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _849(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_502(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,x_count,
  _596)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"backslash_chars":8*_733,
  "leading_zero_hex_digit_chars":8*_757,"other_hex_digit_chars":8*
  _596,"space_chars":8*x_count,"other_body_chars":8*_870,
  "line_crlfs":8*len(eol)*_767,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_111(_375,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"css",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("backslash_count"
  ,_733),("leading_zero_hex_digit_count",_757),(
  "first_escape_pos",_499),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_636),(
  "hex_digit_distribution",_685),("other_body_chars",_870),(
  "space_count",x_count),("other_hex_digit_count",_596),(
  "body_chars",_576))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"css_text":text,"escape_chars":_512,"css_data":
  payload,"css_encoded":encoded}
def _527(byte,mode):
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
def _369(data,mode):
 return"".join(_527(byte,mode)for byte in data).encode("ascii")
def _501(mode):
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
def _862(raw,mode):
 dist=[0]*16;ent=0;first= -1;_710=0;_719=0;u_count=0;brace=0;_729=0
 pat=_501(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_719+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    _729+=1
   for c in digits:
    _710+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_719-u_count-brace-_710
 return(_719,u_count,ent,first,_710,tuple(dist),other,brace,
  _729)
def _188(data,mode,line_size,eol):
 raw=_369(data,mode)
 (_719,u_count,ent,first,_710,dist,other,brace,_729)=_862(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_719,u_count,ent,first,_767,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_710,
  dist,other,brace,_729)
 return body,encoded_chars,stats,lines
def _573(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _188(data,alphabet_mode,line_size,eol)
def _158(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_501(mode)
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
 back=bytes(out);again,_c,_s,_l=_188(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def js_core(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_573(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,x_count,
  _596)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"backslash_chars":8*_733,"u_chars":8*
  _757,"brace_chars":8*x_count,"hex_digit_chars":8*_636,
  "other_body_chars":8*_870,"line_crlfs":8*len(eol)*_767,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _833 else 8*
  len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_158(_375,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"js",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("backslash_count"
  ,_733),("u_count",_757),("first_escape_pos",_499),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_636),("hex_digit_distribution",_685),(
  "other_body_chars",_870),("brace_count",x_count),(
  "first_hex_digit_one_count",_596),("body_chars",_576))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"js_text":text,"escape_chars":_512,"js_data":payload
  ,"js_encoded":encoded}
def _290(byte,mode):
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
def _170(data,mode):
 return"".join(_290(byte,mode)for byte in data).encode("ascii")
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
def _431(raw,mode):
 dist=[0]*16;ent=0;first= -1;_710=0;_719=0;x_count=0;brace=0;_729=0
 pat=_240(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_719+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    _729+=1
   for c in digits:
    _710+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_719-x_count-brace-_710
 return(_719,x_count,ent,first,_710,tuple(dist),other,brace,
  _729)
def _92(data,mode,line_size,eol):
 raw=_170(data,mode)
 (_719,x_count,ent,first,_710,dist,other,brace,_729)=_431(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_719,x_count,ent,first,_767,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_710,
  dist,other,brace,_729)
 return body,encoded_chars,stats,lines
def _286(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _92(data,alphabet_mode,line_size,eol)
def _68(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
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
 back=bytes(out);again,_c,_s,_l=_92(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _595(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_286(payload,alphabet_mode,
  line_size,eol)
 (_733,_757,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,x_count,
  _596)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"backslash_chars":8*_733,"x_chars":8*
  _757,"brace_chars":8*x_count,"hex_digit_chars":8*_636,
  "other_body_chars":8*_870,"line_crlfs":8*len(eol)*_767,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _833 else 8*
  len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_68(_375,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"regex",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("backslash_count"
  ,_733),("x_count",_757),("first_escape_pos",_499),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_636),("hex_digit_distribution",_685),(
  "other_body_chars",_870),("brace_count",x_count),(
  "first_hex_digit_one_count",_596),("body_chars",_576))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"regex_text":text,"escape_chars":_512,"regex_data":
  payload,"regex_encoded":encoded}
_213={}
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
def _317(packed_bytes,n,coder="lzma2",_724="identifiers",bcj
 =False,_440=False,files=1,folders=None,_295=None,
 _393=None):
 if folders is None:
  folders=1;_295=[packed_bytes];_393=[n]
 pack=(1+_7z_u64(0)+_7z_u64(folders)+1+sum(_7z_u64(x)for x in
  _295)+1+1+4*folders+1)
 if coder=="lzma1":
  _334=1+3+_7z_u64(5)+5
 elif coder=="copy":
  _334=1+1
 else:
  _334=1+1+_7z_u64(1)+1
 if bcj:
  _334+=1+4
 unpack=(1+1+_7z_u64(folders)+1+folders*(_7z_u64(2 if bcj else 1)+
  _334)+1+sum(_7z_u64(x)for x in _393)+(_7z_u64(n)if bcj
  else 0)+1+1+4*folders+1)
 if _724=="none":
  name_prop=0;name_bytes=0
 elif _724=="x":
  name_bytes=4;name_prop=1+_7z_u64(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+_7z_u64(1+24*files)+1+24*files
 _582=(1+_7z_u64(files)+name_prop+(32 if _440 else 0)+1)
 total=1+1+pack+unpack+1+_582+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":_582,
  "name_bytes":name_bytes,"name_prop":name_prop}
def _503(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,_436=False,_834=4,coder="lzma2",
 container_mode="primary",_724="identifiers",solid=None,bcj=False,
 _440=False):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 wlit=max(1,_669(v))if v else 0
 _783=chunk_size if coder=="lzma2"else max(1,n)
 _641=[seq[i:i+_783]for i in range(0,n,_783)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;_113=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;_166=0;_347=0
 packed_bits=0;_654=0;decoded=[];ok=True;_295=[]
 for ci,chunk in enumerate(_641):
  base=ci*_783;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;_522=0;counts["uncompressed_chunk"]+=1
   _654+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    _654))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;_347+=pad;packed_bits+=payload+pad
   _295.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,_522,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=_618(chunk,i,window,max_len,overlap,_436)
   _340=ell<min_match
   if lazy and not _340 and i+1<m:
    _899,_dn=_618(chunk,i+1,window,max_len,overlap,_436)
    if _899>=ell+1:
     _340=True
   if _340:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if _834>0 else[];tokens=[];_622=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    _947=_669(ell)
    if _834>0 and arg in ring:
     slot=ring.index(arg);charge=4+_947;tkind="rep_match"
    else:
     slot= -1;charge=20+_947;tkind="explicit_match"
    if _834>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[_834:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   _622+=charge
  if coder=="lzma1":
   choice="lzma";_522=0;payload=_622+32;pad=(-payload)%8;savings=0
   reset="lzma1"
  else:
   _339=_622+32;_869=(-_339)%8;_206=m*wlit
   _644=(-_206)%8
   if 48+_339+_869<=24+_206+_644:
    choice="lzma"
   else:
    choice="uncompressed"
   savings=(24+_206+_644-(48+_339+_869))
   if choice=="lzma":
    _522=48;payload=_339;pad=_869;reset="dict+state+props"
   else:
    _522=24;payload=_206;pad=_644;reset="uncompressed"
    savings= -savings
  chunk_headers+=_522;_347+=pad;packed_bits+=_522+payload+pad
  _295.append((_522+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   _522,payload,pad,savings))
  if choice=="lzma":
   _113+=_622;_166+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    _654+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,_654))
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
   uncomp_bits+=payload;_654+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    _654))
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
 if solid=="nonsolid"and len(_641)>1:
  end_control=8*len(_641)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=_317(packed_bytes,n,coder=coder,_724=_724,bcj=
   bcj,_440=_440,files=files,folders=len(_641)or 1,
   _295=_295 or[0],_393=[len(c)for c in
   _641]or[0])
 else:
  meta=_317(packed_bytes,n,coder=coder,_724=_724,bcj=
   bcj,_440=_440,files=files)
 signature=256;_264=8*meta["bytes"]
 if container_mode=="encoded_header":
  h_bytes=meta["bytes"];_261=24+8*h_bytes+8
  enc=_317(_261//8,h_bytes);_761=1+enc["pack"]+enc["unpack"]+1
  _264=8*_761+_261
  meta=dict(meta,bytes=_761,encoded_header_packed=_261)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  _264=0
 elif container_mode=="no_container":
  signature=0;_264=0
 _284=_113+uncomp_bits
 split={"signature":signature,"metadata":_264,"chunk_headers":
  chunk_headers,"tokens":_284,"end_marker":_166,
  "padding":_347,"end_control":end_control}
 total=sum(split.values());payload=_284+_166;header=total-payload
 fixed=total-_284
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(_641),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
_213={}
def _256(byte,mode):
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
def _153(data,mode):
 return"".join(_256(byte,mode)for byte in data).encode("ascii")
def _221(mode):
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
def _514(raw,mode):
 dist=[0]*16;ent=0;first= -1;_710=0;dollar=0;quote=0;_719=0;u_count=0
 zero=0;one=0;pat=_221(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_719+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    _710+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_719-u_count-zero-one-_710
 return(dollar,quote,_719,u_count,zero,one,ent,first,_710,tuple
  (dist),other)
def _101(data,mode,line_size,eol):
 raw=_153(data,mode)
 (dollar,quote,_719,u_count,zero,one,ent,first,_710,dist,other)\
  =_514(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_719,u_count,zero,one,ent,first,_767,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,_710,dist,other)
 return body,encoded_chars,stats,lines
def _258(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _101(data,alphabet_mode,line_size,eol)
def _79(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_221(mode)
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
 back=bytes(out);again,_c,_s,_l=_101(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _567(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_258(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_733,u_count,zero_count,one_count,
  _512,_499,_767,_563,max_line_len,mean_line_len
  ,_636,_685,_870)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_733,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  _636,"other_body_chars":8*_870,"line_crlfs":8*len(eol)*
  _767,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _833
  else 8*len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_79(_375,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"shell",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_733)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",_499),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_636),(
  "hex_digit_distribution",_685),("other_body_chars",_870),(
  "body_chars",_576))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"shell_text":text,"escape_chars":_512,"shell_data":
  payload,"shell_encoded":encoded}
_404=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def _285(byte,mode):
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
def _177(data,mode):
 return"".join(_285(byte,mode)for byte in data).encode("ascii")
def _226(mode):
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
def _477(raw,mode):
 _665=mode in _404;dist=[0]*(8 if _665 else 16);ent=0;first= -1
 dollar=0;quote=0;_719=0;u_count=0;x_count=0;_456=0;_710=0
 pat=_226(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_719+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if _665:
    _456+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _710+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_719-u_count-x_count-_456-_710
 return(dollar,quote,_719,u_count,x_count,_456,ent,first,
  _710,tuple(dist),other)
def _84(data,mode,line_size,eol):
 raw=_177(data,mode)
 (dollar,quote,_719,u_count,x_count,_456,ent,first,_710,
  dist,other)=_477(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_285(byte,mode).encode("ascii")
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
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_719,u_count,x_count,_456,ent,first,
  _767,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,_710,dist,other)
 return body,encoded_chars,stats,lines
def _250(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _84(data,alphabet_mode,line_size,eol)
def _74(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_226(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in _404:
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
 back=bytes(out);again,_c,_s,_l=_84(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _554(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_250(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_733,u_count,x_count,octal_digit_count,
  _512,_499,_767,_563,max_line_len,mean_line_len
  ,_636,_685,_870)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_733,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  _636,"other_body_chars":8*_870,"line_crlfs":8*len(eol)*
  _767,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _833
  else 8*len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_74(_375,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"octal",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_733)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_499),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _636),("digit_distribution",_685),("other_body_chars",
  _870),("body_chars",_576))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"octal_text":text,"escape_chars":_512,"octal_data":
  payload,"octal_encoded":encoded}
_129=("octalesc",)
def _429(byte,mode):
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
def _259(data,mode):
 return"".join(_429(byte,mode)for byte in data).encode("ascii")
def _350(mode):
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
def _750(raw,mode):
 _665=mode in _129;dist=[0]*(8 if _665 else 16);ent=0
 first= -1;dollar=0;quote=0;_719=0;u_count=0;x_count=0;_456=0;_710=0
 pat=_350(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_719+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if _665:
    _456+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _710+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_719-u_count-x_count-_456-_710
 return(dollar,quote,_719,u_count,x_count,_456,ent,first,
  _710,tuple(dist),other)
def _176(data,mode,line_size,eol):
 raw=_259(data,mode)
 (dollar,quote,_719,u_count,x_count,_456,ent,first,_710,
  dist,other)=_750(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_429(byte,mode).encode("ascii")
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
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_719,u_count,x_count,_456,ent,first,
  _767,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,_710,dist,other)
 return body,encoded_chars,stats,lines
def _460(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _176(data,alphabet_mode,line_size,eol)
def _128(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_350(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in _129:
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
 back=bytes(out);again,_c,_s,_l=_176(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _809(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_460(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_733,u_count,x_count,octal_digit_count,
  _512,_499,_767,_563,max_line_len,mean_line_len
  ,_636,_685,_870)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_733,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  _636,"other_body_chars":8*_870,"line_crlfs":8*len(eol)*
  _767,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _833
  else 8*len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_128(_375,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"hex",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_733)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_499),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _636),("digit_distribution",_685),("other_body_chars",
  _870),("body_chars",_576))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"hex_text":text,"escape_chars":_512,"hex_data":
  payload,"hex_encoded":encoded}
_289=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
_53=("octalesc",)
def _241(byte,mode):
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
def _123(data,mode):
 return"".join(_241(byte,mode)for byte in data).encode("ascii")
def _146(mode):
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
def _205(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def _388(raw,mode):
 _492=mode in _289;_665=mode in _53
 if _492:
  dist=[0]*2
 elif _665:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;_719=0;zero_count=0;x_count=0
 _456=0;_710=0;_330=0;pat=_146(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_205(m,mode);b_count+=token.count(98)
   _719+=token.count(92);x_count+=token.count(120)
   if _492:
    _330+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _665:
    _456+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _710+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-_719-zero_count-x_count-_456\
  -_710
 return(b_count,one_count,_719,zero_count,x_count,_456,ent,
  first,_710,tuple(dist),other,_330)
def _70(data,mode,line_size,eol):
 raw=_123(data,mode)
 (b_count,one_count,_719,zero_count,x_count,_456,ent,first,
  _710,dist,other,_330)=_388(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_241(byte,mode).encode("ascii")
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
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,_719,zero_count,x_count,_456,ent,
  first,_767,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,_710,dist,other,_330)
 return body,encoded_chars,stats,lines
def _185(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _70(data,alphabet_mode,line_size,eol)
def _61(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_146(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_205(m,mode)
   if mode in _289:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _53:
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
 back=bytes(out);again,_c,_s,_l=_70(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _466(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_185(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,_733,zero_count,x_count,octal_digit_count,
  _512,_499,_767,_563,max_line_len,mean_line_len
  ,_636,_685,_870,binary_digit_count)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*_733,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*_636,"other_body_chars":8*_870,
  "line_crlfs":8*len(eol)*_767,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _833 else 8*len(_417),"footer_crlf":0 if
  _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_61(_375,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"binary",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",_733),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",_499),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_636),(
  "digit_distribution",_685),("other_body_chars",_870),(
  "body_chars",_576),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"binary_text":text,"escape_chars":_512,"binary_data"
  :payload,"binary_encoded":encoded}
_229=("primary","boundary","check","minimal","chrprint")
_40=("primary","boundary","check","minimal","chrprint",
 "dent")
_32=("binesc",);_42=("octalesc",)
def _154(byte,mode):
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
def _106(data,mode):
 return"".join(_154(byte,mode)for byte in data).encode("ascii"
  )
def _131(mode):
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
def _147(m,mode):
 return m.group(1)
def _248(raw,mode):
 _379=mode in _40;_492=mode in _32
 _665=mode in _42
 if _379:
  dist=[0]*10
 elif _492:
  dist=[0]*2
 elif _665:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;_719=0;binary_digit_count=0
 x_count=0;_456=0;_710=0;pat=_131(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_147(m,mode);d_count+=token.count(100)
   _719+=token.count(92);x_count+=token.count(120)
   if _379:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _492:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif _665:
    _456+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _710+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-_719-binary_digit_count-x_count\
  -_456-_710
 total_digit_count=decimal_digit_count+binary_digit_count+_456+_710
 return(d_count,decimal_digit_count,_719,binary_digit_count,x_count,
  _456,ent,first,_710,tuple(dist),other,total_digit_count)
def _59(data,mode,line_size,eol):
 raw=_106(data,mode)
 (d_count,decimal_digit_count,_719,binary_digit_count,x_count,
  _456,ent,first,_710,dist,other,total_digit_count)=_248(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_154(byte,mode).encode("ascii")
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
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,_719,binary_digit_count,x_count,
  _456,ent,first,_767,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,_710,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def _169(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _59(data,alphabet_mode,line_size,eol)
def _44(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_131(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_147(m,mode)
   if mode in _229:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _32:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _42:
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
 back=bytes(out);again,_c,_s,_l=_59(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _406(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_169(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,_733,binary_digit_count,x_count,
  octal_digit_count,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,
  total_digit_count)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*_733,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*_636,"other_body_chars":8*
  _870,"line_crlfs":8*len(eol)*_767,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _833 else 8*len(_417),
  "footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_44(_375,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"decimal",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  _733),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _499),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_636),("digit_distribution",
  _685),("other_body_chars",_870),("body_chars",_576),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"decimal_text":text,"escape_chars":_512,
  "decimal_data":payload,"decimal_encoded":encoded}
_210=("primary","boundary","check","minimal","chrprint")
_51=("primary","boundary","check","minimal","chrprint")
_22=("descesc","dent");_35=("binesc",)
_41=("octalesc",)
def _165(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _134(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _149(byte,mode):
 if mode=="minimal":
  return"\\t"+_134(byte)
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
  return"\\t"+_165(byte)
 return"\\t"+_165(byte)
def _86(data,mode):
 return"".join(_149(byte,mode)for byte in data).encode("ascii"
  )
def _115(mode):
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
def _83(m,mode):
 return m.group(1)
def _249(raw,mode):
 _395=mode in _51
 _379=mode in _22
 _492=mode in _35;_665=mode in _41
 if _395:
  dist=[0]*3
 elif _379:
  dist=[0]*10
 elif _492:
  dist=[0]*2
 elif _665:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;_719=0;decimal_digit_count=0
 x_count=0;_456=0;_710=0;pat=_115(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_83(m,mode)
   t_count+=token.count(116);_719+=token.count(92);x_count+=token.count(120)
   if _395:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _379:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _492:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _665:
    _456+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _710+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-_719-decimal_digit_count\
  -x_count-_456-_710
 total_digit_count=ternary_digit_count+decimal_digit_count+_456+_710
 return(t_count,ternary_digit_count,_719,decimal_digit_count,x_count
  ,_456,ent,first,_710,tuple(dist),other,total_digit_count)
def _63(data,mode,line_size,eol):
 raw=_86(data,mode)
 (t_count,ternary_digit_count,_719,decimal_digit_count,x_count,
  _456,ent,first,_710,dist,other,total_digit_count)=_249(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_149(byte,mode).encode("ascii")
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
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,_719,decimal_digit_count,x_count
  ,_456,ent,first,_767,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,_710,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def _175(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _63(data,alphabet_mode,line_size,eol)
def _50(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_115(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_83(m,mode)
   if mode in _210:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _35:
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
 back=bytes(out);again,_c,_s,_l=_63(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _398(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_175(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,_733,decimal_digit_count,x_count,
  octal_digit_count,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,
  total_digit_count)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*_733,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*_636,"other_body_chars":8*
  _870,"line_crlfs":8*len(eol)*_767,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _833 else 8*len(_417),
  "footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_50(_375,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"ternary",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  _733),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _499),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_636),("digit_distribution",
  _685),("other_body_chars",_870),("body_chars",_576),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"ternary_text":text,"escape_chars":_512,
  "ternary_data":payload,"ternary_encoded":encoded}
_99=("primary","boundary","check","minimal","chrprint")
_15=("primary","boundary","check","minimal",
 "chrprint")
_2=("ternesc",);_3=("descesc","dent")
_7=("binesc",);_13=("octalesc",)
def _82(byte):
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
def _0(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _75(byte,mode):
 if mode=="minimal":
  return"\\q"+_64(byte)
 if mode=="ternesc":
  return"\\t"+_0(byte)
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
  return"\\q"+_82(byte)
 return"\\q"+_82(byte)
def _46(data,mode):
 return"".join(_75(byte,mode)for byte in data).encode(
  "ascii")
def _67(mode):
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
def _34(m,mode):
 return m.group(1)
def _118(raw,mode):
 _164=mode in _15
 _395=mode in _2
 _379=mode in _3
 _492=mode in _7
 _665=mode in _13
 if _164:
  dist=[0]*4
 elif _395:
  dist=[0]*3
 elif _379:
  dist=[0]*10
 elif _492:
  dist=[0]*2
 elif _665:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;_719=0;ternary_digit_count=0
 x_count=0;_456=0;_710=0;pat=_67(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_34(m,mode)
   q_count+=token.count(113);_719+=token.count(92);x_count+=token.count(120)
   if _164:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _395:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _379:
    for c in digits:
     dist[c-48]+=1
   elif _492:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _665:
    _456+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _710+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-_719-ternary_digit_count\
  -x_count-_456-_710
 total_digit_count=quaternary_digit_count+ternary_digit_count+_456\
  +_710
 return(q_count,quaternary_digit_count,_719,ternary_digit_count,
  x_count,_456,ent,first,_710,tuple(dist),other,
  total_digit_count)
def _17(data,mode,line_size,eol):
 raw=_46(data,mode)
 (q_count,quaternary_digit_count,_719,ternary_digit_count,x_count,
  _456,ent,first,_710,dist,other,total_digit_count)=_118(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_75(byte,mode).encode("ascii")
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
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,_719,ternary_digit_count,
  x_count,_456,ent,first,_767,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_710,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _80(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _17(data,alphabet_mode,line_size,eol)
def _12(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_67(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_34(m,mode)
   if mode in _99:
    value=int(digits,4)
   elif mode in _2:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _7:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _13:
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
 back=bytes(out);again,_c,_s,_l=_17(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _141(seq,line_size=64,alphabet_mode="primary",_335
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_80(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,_733,ternary_digit_count,x_count,
  octal_digit_count,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,
  total_digit_count)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*_733,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_636,
  "other_body_chars":8*_870,"line_crlfs":8*len(eol)*_767,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _833 else 8*
  len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_12(_375,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"quaternary",data_mode,n,8*len(_480),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  _733),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _499),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_636),("digit_distribution",
  _685),("other_body_chars",_870),("body_chars",_576),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"quaternary_text":text,"escape_chars":_512,
  "quaternary_data":payload,"quaternary_encoded":encoded}
_187=("primary","boundary","check","minimal","chrprint")
_43=("primary","boundary","check","minimal","chrprint")
_4=("quatesc",);_25=("ternesc",)
_18=("descesc","dent");_33=("binesc",)
_49=("octalesc",)
def _171(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def _135(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def _1(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def _14(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _145(byte,mode):
 if mode=="minimal":
  return"\\5"+_135(byte)
 if mode=="quatesc":
  return"\\q"+_1(byte)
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
  return"\\5"+_171(byte)
 return"\\5"+_171(byte)
def _94(data,mode):
 return"".join(_145(byte,mode)for byte in data).encode("ascii"
  )
def _120(mode):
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
def _81(m,mode):
 return m.group(1)
def _281(raw,mode):
 _312=mode in _43
 _164=mode in _4
 _395=mode in _25
 _379=mode in _18
 _492=mode in _33;_665=mode in _49
 if _312:
  dist=[0]*5
 elif _164:
  dist=[0]*4
 elif _395:
  dist=[0]*3
 elif _379:
  dist=[0]*10
 elif _492:
  dist=[0]*2
 elif _665:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;_719=0
 quaternary_digit_count=0;x_count=0;_456=0;_710=0
 pat=_120(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_81(m,mode)
   if _312:
    five_count+=token.count(53)
   _719+=token.count(92);x_count+=token.count(120)
   if _312:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _164:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _395:
    for c in digits:
     dist[c-48]+=1
   elif _379:
    for c in digits:
     dist[c-48]+=1
   elif _492:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _665:
    _456+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _710+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-_719-quaternary_digit_count\
  -x_count-_456-_710
 total_digit_count=senary_digit_count+quaternary_digit_count+_456+_710
 return(five_count,senary_digit_count,_719,quaternary_digit_count,
  x_count,_456,ent,first,_710,tuple(dist),other,
  total_digit_count)
def _56(data,mode,line_size,eol):
 raw=_94(data,mode)
 (five_count,senary_digit_count,_719,quaternary_digit_count,x_count,
  _456,ent,first,_710,dist,other,total_digit_count)=_281(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_145(byte,mode).encode("ascii")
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
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,_719,quaternary_digit_count,
  x_count,_456,ent,first,_767,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_710,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _167(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _56(data,alphabet_mode,line_size,eol)
def _47(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_120(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_81(m,mode)
   if mode in _187:
    value=int(digits,5)
   elif mode in _4:
    value=int(digits,4)
   elif mode in _25:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _33:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _49:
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
 back=bytes(out);again,_c,_s,_l=_56(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _377(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_167(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,_733,quaternary_digit_count,x_count,
  octal_digit_count,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,
  total_digit_count)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*_733,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_636,
  "other_body_chars":8*_870,"line_crlfs":8*len(eol)*_767,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _833 else 8*
  len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_47(_375,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"quinary",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",_733),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_499),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _636),("digit_distribution",_685),("other_body_chars",
  _870),("body_chars",_576),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"quinary_text":text,"escape_chars":_512,
  "quinary_data":payload,"quinary_encoded":encoded}
_305=("primary","boundary","check","minimal","chrprint")
_55=("primary","boundary","check","minimal","chrprint")
_26=("octesc",);_11=("septesc",)
_48=("senesc",);_31=("quinesc",)
_9=("quatesc",);_37=("ternesc",)
_36=("descesc","dent");_39=("binesc",)
_57=("octalesc",)
def _218(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def _173(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def _10(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def _8(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def _38(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def _30(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def _5(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def _28(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _222(byte,mode):
 if mode=="minimal":
  return"\\9"+_173(byte)
 if mode=="octesc":
  return"\\8"+_10(byte)
 if mode=="septesc":
  return"\\7"+_8(byte)
 if mode=="senesc":
  return"\\6"+_38(byte)
 if mode=="quinesc":
  return"\\5"+_30(byte)
 if mode=="quatesc":
  return"\\q"+_5(byte)
 if mode=="ternesc":
  return"\\t"+_28(byte)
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
  return"\\9"+_218(byte)
 return"\\9"+_218(byte)
def _119(data,mode):
 return"".join(_222(byte,mode)for byte in data).encode("ascii")
def _148(mode):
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
def _98(m,mode):
 return m.group(1)
def _322(raw,mode):
 _508=mode in _55;_252=mode in _26
 _216=mode in _11
 _489=mode in _48;_312=mode in _31
 _164=mode in _9
 _395=mode in _37
 _379=mode in _36;_492=mode in _39
 _665=mode in _57
 if _508:
  dist=[0]*9
 elif _252:
  dist=[0]*8
 elif _216:
  dist=[0]*7
 elif _489:
  dist=[0]*6
 elif _312:
  dist=[0]*5
 elif _164:
  dist=[0]*4
 elif _395:
  dist=[0]*3
 elif _379:
  dist=[0]*10
 elif _492:
  dist=[0]*2
 elif _665:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;nine_count=0;nonary_digit_count=0;_719=0;octonary_digit_count=0
 x_count=0;_456=0;_710=0;pat=_148(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_98(m,mode)
   if _508:
    nine_count+=token.count(57)
   _719+=token.count(92);x_count+=token.count(120)
   if _508:
    nonary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _252:
    octonary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _216:
    for c in digits:
     dist[c-48]+=1
   elif _489:
    for c in digits:
     dist[c-48]+=1
   elif _312:
    for c in digits:
     dist[c-48]+=1
   elif _164:
    for c in digits:
     dist[c-48]+=1
   elif _395:
    for c in digits:
     dist[c-48]+=1
   elif _379:
    for c in digits:
     dist[c-48]+=1
   elif _492:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _665:
    _456+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _710+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nine_count-nonary_digit_count-_719-octonary_digit_count\
  -x_count-_456-_710
 total_digit_count=nonary_digit_count+octonary_digit_count+_456+_710
 return(nine_count,nonary_digit_count,_719,octonary_digit_count,
  x_count,_456,ent,first,_710,tuple(dist),other,
  total_digit_count)
def _71(data,mode,line_size,eol):
 raw=_119(data,mode)
 (nine_count,nonary_digit_count,_719,octonary_digit_count,x_count,
  _456,ent,first,_710,dist,other,total_digit_count)=_322(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_222(byte,mode).encode("ascii")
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
 _767=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nine_count,nonary_digit_count,_719,octonary_digit_count,
  x_count,_456,ent,first,_767,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_710,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _203(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _71(data,alphabet_mode,line_size,eol)
def _65(body,mode,line_size,eol,_737):
 if not body:
  return b""if not _737 else None
 _821=[];pos=0
 for idx,ln in enumerate(_737):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_821.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _821:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_821)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_148(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_98(m,mode)
   if mode in _305:
    value=int(digits,9)
   elif mode in _26:
    value=int(digits,8)
   elif mode in _11:
    value=int(digits,7)
   elif mode in _48:
    value=int(digits,6)
   elif mode in _31:
    value=int(digits,5)
   elif mode in _9:
    value=int(digits,4)
   elif mode in _37:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _39:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _57:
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
 back=bytes(out);again,_c,_s,_l=_71(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _504(seq,line_size=64,alphabet_mode="primary",_335=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_397(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_669(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _792=(data_bits+7)//8;data_bytes=dict_bytes+_792
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_792*8-data_bits)).to_bytes(_792,"big")if _792 else b""
  else:
   sym=bytes(_792)
  payload=dictionary+sym;byte_pad=_792*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  _498=(f"-----begin {member_name}-----")
  _417=(f"-----end {member_name}-----")
 else:
  _498=(f"-----BEGIN {member_name}-----")
  _417=(f"-----END {member_name}-----")
 _480=_498.encode()+eol;_473=_417.encode()+eol
 encoded,_576,stats,lines=_203(payload,alphabet_mode,
  line_size,eol)
 (nine_count,nonary_digit_count,_733,octonary_digit_count,x_count,
  octal_digit_count,_512,_499,_767,_563,
  max_line_len,mean_line_len,_636,_685,_870,
  total_digit_count)=stats
 _731=len(lines)
 _833=container_mode in("no_header_footer","header_footer_excluded")
 _609=b""if _833 else _480
 _615=b""if _833 else _473;body=encoded+(eol if lines else b"")
 text=_609+body+_615
 split={"header":0 if _833 else 8*len(_498),"header_crlf":0 if
  _833 else 8*len(eol),"nine_chars":8*nine_count,"nonary_digit_chars"
  :8*nonary_digit_count,"backslash_chars":8*_733,
  "octonary_digit_chars":8*octonary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_636,
  "other_body_chars":8*_870,"line_crlfs":8*len(eol)*_767,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _833 else 8*
  len(_417),"footer_crlf":0 if _833 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _391=data_bits;_522=total-_391;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _833:
   if not raw.startswith(_480):
    ok=False
   raw=raw[len(_480):]
   if not raw.endswith(_473):
    ok=False
   raw=raw[:len(raw)-len(_473)]if _473 else raw
  _375=raw
  if _375!=body:
   ok=False
  _357=_65(_375,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _357 is None:
   ok=False;_357=b""
  _625=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_357)!=_625:
   ok=False
  if alphabet_mode=="check":
   if len(_357)<4:
    ok=False;_357=b""
   else:
    body,chk=(_357[:-4],_357[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _357=body
  if _357!=payload:
   ok=False
  if len(_357)!=data_bytes:
   ok=False
  fork=_357
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_192=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_192-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_654=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_654+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_654))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+_522/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+_522\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 _785=((0,n,"nonary",data_mode,n,8*len(_480),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_498,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_731,len(_480),_576,_767,byte_pad,len
  (text),_576,_731,_512,len(_473),len(
  _473),len(text),line_size,data_mode,len(_480),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_498.encode()),tuple(_417.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_480)),("data_bytes",data_bytes),("lines",
  _731),("encoded_chars",_576),("line_breaks",_767),(
  "escape_count",_512),("text_bytes",len(text)),("nine_count",
  nine_count),("nonary_digit_count",nonary_digit_count),(
  "backslash_count",_733),("octonary_digit_count",
  octonary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_499),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _636),("digit_distribution",_685),("other_body_chars",
  _870),("body_chars",_576),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":_522,"preamble":_522,
  "payload":_391,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _785,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_767,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_522,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_767,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_767,"archive_pad_bytes":_767,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_731,_576,_767,_576),
  "trailer_hex":(tuple(_473),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_480),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_480),"main_block":len
  (_480),"file_block":len(_480),"archive_block_bytes":len(
  _480)+len(_473),"dir_offset":len(_480),
  "dir_length":_731,"offsets":(len(_480),),"header_bytes":
  _480,"nonary_text":text,"escape_chars":_512,"nonary_data"
  :payload,"nonary_encoded":encoded}
def _199(ids):
 key=tuple(ids)
 if key in _213:
  return _213[key]
 result=_6(list(ids));_213[key]=result
 return result
def _6(ids):
 freq=_491(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=_116(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=_504(ids)
 _202=float(_504(ids,alphabet_mode="octesc")["total"])
 _152=float(_504(ids,alphabet_mode="septesc")["total"])
 _392=float(_504(ids,alphabet_mode="senesc")["total"])
 _262=float(_377(ids)["total"])
 _136=float(_141(ids)["total"])
 _253=float(_398(ids)["total"])
 _280=float(_406(ids)["total"])
 _323=float(_466(ids)["total"])
 _696=float(_809(ids)["total"]);_517=float(_554(ids)["total"])
 _449=float(_567(ids)["total"])
 _479=float(_595(ids)["total"]);_927=float(js_core(ids)["total"])
 _746=float(_849(ids)["total"]);_616=float(_688(ids)["total"])
 _604=float(_801(ids)["total"]);_599=float(_721(ids)["total"])
 _530=float(_675(ids)["total"]);_692=float(_828(ids)["total"])
 _822=float(qp_core(ids)["total"]);_405=float(_513(ids)["total"])
 _740=float(_820(ids)["total"])
 _327=float(_464(ids)["total"])
 _314=float(_488(ids)["total"])
 _329=float(_439(ids)["total"])
 _387=float(_452(ids)["total"])
 _414=float(_518(ids)["total"])
 _380=float(_453(ids)["total"])
 _353=float(_475(ids)["total"])
 _578=float(_714(ids)["total"]);_795=float(_873(ids)["total"])
 _698=float(_920(ids)["total"]);_787=float(_911(ids)["total"])
 _667=float(_940(ids)["total"]);_754=float(_852(ids)["total"])
 _687=float(_922(ids)["total"]);_732=float(_950(ids)["total"])
 _745=float(_923(ids)["total"]);_720=float(_805(ids)["total"])
 _727=float(_872(ids)["total"]);_723=float(_925(ids)["total"])
 _797=float(_937(ids)["total"]);_760=float(_817(ids)["total"])
 _889=float(ar_core(ids)["total"]);_544=float(_697(ids)["total"])
 _773=float(_896(ids)["total"])
 _344=float(_503(ids)["total"])
 _777=float(_893(ids)["total"]);_535=float(_673(ids)["total"])
 _584=float(_735(ids)["total"]);_860=float(xz_core(ids)["total"])
 _519=float(_624(ids)["total"]);_751=float(_886(ids)["total"])
 _197=float(_270(ids,0.5)[0])if n else 0.0
 _454=float(_602(ids)["total"])
 _635=float(_772(ids)["total"]);_655=float(_748(ids)["total"])
 _798=float(_877(ids)["total"]);_568=float(_677(ids)["total"])
 _700=float(_863(ids)["total"])
 _359=float(_427(ids)["total"])
 _766=float(_879(ids)["total"]);_653=float(_715(ids)["total"])
 _343=float(_420(ids)["total"])
 _266=float(_412(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];elias_c=_540(ids)
 pm_c=pm_core(ids);gol=_433(ids);rans_c=_755(ids);tans_c=_782(ids)
 _793,_,_=_381(freq)
 _564=float(sum(f*_793[x]for x,f in freq.items()))
 _307=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 l_ideal=n*h_bits;_,_835=lz_bits(ids);bwt=_811(ids);ppm=_832(ids)
 ctw=_885(ids);rep=_198(ids);dmc=_949(ids)
 _638=float(_743(ids)["total"])
 _332=[("nonary",b_lz),("octonary",_202),("septenary",
  _152),("senary",_392),("quinary",_262),(
  "quaternary",_136),("ternary",_253),("decimal",
  _280),("binary",_323),("hex",_696),("octal",
  _517),("shell",_449),("regex",_479),("js",_927
  ),("css",_746),("hent",_616),("uesc",_604),("utf7",
  _599),("puny",_530),("pct",_692),("qp",_822),(
  "base91",_405),("z85",_740),("base45",_327),(
  "base62",_314),("base58",_329),("base85",_387),
  ("base16",_414),("base32",_380),("base64",_353)
  ,("yenc",_578),("xxe",_795),("uue",_698),("hqx",
  _787),("hog",_667),("grp",_754),("wad",_687),("pak"
  ,_732),("zoo",_745),("arc",_720),("lha",_727),(
  "arj",_723),("cab",_797),("rar",_760),("ar",_889),(
  "cpio",_544),("tar",_773),("7z",_344),("zip",
  _777),("zlib",_535),("gzip",_584),("xz",_860),(
  "bzip2",_519),("lzx",_751),("lznt1",_454),("lzrw",
  _635),("lzjb",_655),("lzf",_798),("lzma",_568),(
  "lzo",_700),("snappy",_359),("lz4",_766),("zstd",
  _653),("brotli",_343),("deflate",_266),("lzss",
  _638),("lzw",float(_918(ids)["total"])),("lz77",_638),(
  "adaptive_huffman",float(_288(ids))),("elias_delta",float(
  elias_c["totals"]["delta"])),("elias_gamma",float(elias_c["totals"][
  "gamma"])),("elias_omega",float(elias_c["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",_564),("shannon_length",_307),("fixed_length",
  float(n*_669(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",l_ideal),("arithmetic_terminated",l_ideal+2 if n
  else 0.0),("adaptive_arithmetic",_197),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",_835)]
 _483=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  _332)
 elems=core["elements"];counts=core["counts"];_712=counts.get("literal",0)
 rep_n=0;_633=0;token_n=_712;_345=core["archive_blocks"]
 _239=core["extra_n"];chunk_n=core["chunks"]
 def _742(vals):
  return(r12(mean_of(vals)),r12(_770(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(pop_std(vals)))
 def _769(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def _541(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];_884=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 lit_top=sorted(_884,key=lambda r:(-r[1],repr(r[0])))[:10]
 _651=sorted(_884,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=_669(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 _663=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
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
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];_461=[e[6]for e in elems]
 _267=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-l_ideal),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),token_n,_712,rep_n,_633,chunk_n,
  _345,_239,n,r12(ratio(token_n,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+_633,token_n)),_742(ml_vals),_742(of_vals)
  ,_742(_461),_769(ml_vals),_769(of_vals),_769
  (core["rep_slots"]),_769([e[2]for e in elems]),_663,(core[
  "wlit"],core["chunk_size"],core["window"]),(chunk_n,_345,
  _239),(token_n,chunk_n,n),tuple(lit_top),tuple(_651),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  savings,_541((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),_541((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",chunk_n,chunk_n),("header_block",_345,chunk_n),(
  "extra_block",_239,chunk_n),("token",token_n,token_n),(
  "literal",_712,token_n),("rep_match",rep_n,token_n),(
  "explicit_match",_633,token_n),("match",rep_n+_633,token_n)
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
 _471=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 _472,prev=[],None
 for k in ks:
  pc=_504(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   diffs_p=(0.0,)*6
  else:
   diffs_p=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  _472.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+diffs_p);prev=vals
 _313=(_267,_483,_471,tuple(_472))
 primary=per_token
 def _476(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=_504(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def _626(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 _362=[_476("line_76",line_size=76),_476("line_72",
  line_size=72),_476("no_wrapping",line_size=0),_476(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),_476
  ("minimal_nonary",alphabet_mode="minimal"),_476(
  "octonary_escape",alphabet_mode="octesc"),_476(
  "septenary_escape",alphabet_mode="septesc"),_476("senary_escape"
  ,alphabet_mode="senesc"),_476("quinary_escape",alphabet_mode=
  "quinesc"),_476("quaternary_escape",alphabet_mode="quatesc"),
  _476("ternary_escape",alphabet_mode="ternesc"),_476(
  "decimal_escape",alphabet_mode="descesc"),_476("decimal_entity",
  alphabet_mode="dent"),_476("binary_escape",alphabet_mode=
  "binesc"),_476("hex_escape",alphabet_mode="hexesc"),_476(
  "octal_escape",alphabet_mode="octalesc"),_476("shell_escape",
  alphabet_mode="shellesc"),_476("regex_escape",alphabet_mode=
  "regexesc"),_476("js_escape",alphabet_mode="jsesc"),_476(
  "css_escape",alphabet_mode="cssesc"),_476("html_entity",
  alphabet_mode="hent"),_476("chr_printable",alphabet_mode=
  "chrprint"),_476("checksum_double_sha256",alphabet_mode="check")
  ,_476("lf",line_mode="lf"),_476("longer_label",label_mode
  ="longer"),_476("no_header_footer",container_mode=
  "no_header_footer"),_476("header_footer_excluded",container_mode
  ="header_footer_excluded"),_476("crlfs_excluded",container_mode=
  "crlfs_excluded"),_476("container_excluded",container_mode=
  "data_only"),_476("data_8bit",data_mode="byte8"),_476(
  "data_utf8_newline",data_mode="utf8"),_476("data_dictionary",
  data_mode="dictionary"),_476("reversed",list(reversed(ids))),
  _476("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),_476("hapax_removed",[x for x in ids if x not in hapax]),
  _476("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  _362.append(_476(f"cap_{cap_k}_overflow",_626(
   cap_k)))
 half=n//2
 nv_rows=[_476("first_half",ids[:half]),_476("second_half",
  ids[half:]),_476("even_positions",ids[1::2]),_476(
  "odd_positions",ids[0::2])]
 if hapax:
  _704=_397(hapax)[0];_818=[x for x in ids if x!=_704]
 else:
  _818=list(ids)
 dup_ids=[]
 for x in ids:
  dup_ids.append(x)
  if x in hapax:
   dup_ids.append(x)
 _415=[_476("drop_one_hapax_type",_818),_476(
  "duplicate_hapax",dup_ids)]
 variants=(tuple(_362),tuple(nv_rows),tuple(_415))
 sgt=sgt_raw(freq)if n else{"h":0.0,"p0":0.0}
 _934=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=_629(freq)[0];katz_h=_366(freq)[0];jm_h=_642(jm_qs(freqs))
 kn_h,mkn_h,_=_593(freq);wb_h,_738,_=_548(freq)
 ent_raw,_943,sd_b=_139(ids);huff_l=ratio(_564,n)
 _759=ratio(_307,n);fixed_l=float(_669(v))if v>1 else 0.0
 _458=(_270(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(_835,n)
 lz_c=len(_566(ids)["phrases"]);lz_norm=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 ppm_esc=ratio(sum(ppm["escape_counts"].values()),n)
 ent_raw=[("nonary",ratio(b_lz,n)*ln2),("octonary",ratio(_202,n
  )*ln2),("septenary",ratio(_152,n)*ln2),("senary",ratio(
  _392,n)*ln2),("quinary",ratio(_262,n)*ln2),(
  "quaternary",ratio(_136,n)*ln2),("ternary",ratio(
  _253,n)*ln2),("decimal",ratio(_280,n)*ln2),("binary",
  ratio(_323,n)*ln2),("hex",ratio(_696,n)*ln2),("octal",
  ratio(_517,n)*ln2),("shell",ratio(_449,n)*ln2),("regex",
  ratio(_479,n)*ln2),("js",ratio(_927,n)*ln2),("css",ratio(
  _746,n)*ln2),("hent",ratio(_616,n)*ln2),("uesc",ratio(
  _604,n)*ln2),("utf7",ratio(_599,n)*ln2),("puny",ratio(
  _530,n)*ln2),("pct",ratio(_692,n)*ln2),("qp",ratio(_822,
  n)*ln2),("base91",ratio(_405,n)*ln2),("z85",ratio(_740,n)*
  ln2),("base45",ratio(_327,n)*ln2),("base62",ratio(_314,
  n)*ln2),("base58",ratio(_329,n)*ln2),("base85",ratio(
  _387,n)*ln2),("base16",ratio(_414,n)*ln2),("base32",
  ratio(_380,n)*ln2),("base64",ratio(_353,n)*ln2),("yenc"
  ,ratio(_578,n)*ln2),("xxe",ratio(_795,n)*ln2),("uue",ratio(
  _698,n)*ln2),("hqx",ratio(_787,n)*ln2),("hog",ratio(_667
  ,n)*ln2),("grp",ratio(_754,n)*ln2),("wad",ratio(_687,n)*ln2),
  ("pak",ratio(_732,n)*ln2),("zoo",ratio(_745,n)*ln2),("arc",
  ratio(_720,n)*ln2),("lha",ratio(_727,n)*ln2),("arj",ratio(
  _723,n)*ln2),("cab",ratio(_797,n)*ln2),("rar",ratio(_760
  ,n)*ln2),("ar",ratio(_889,n)*ln2),("cpio",ratio(_544,n)*ln2),
  ("tar",ratio(_773,n)*ln2),("7z",ratio(_344,n)*ln2),("zip",
  ratio(_777,n)*ln2),("zlib",ratio(_535,n)*ln2),("gzip",ratio(
  _584,n)*ln2),("xz",ratio(_860,n)*ln2),("bzip2",ratio(
  _519,n)*ln2),("lzx",ratio(_751,n)*ln2),("lznt1",ratio(
  _454,n)*ln2),("lzrw",ratio(_635,n)*ln2),("lzjb",ratio(
  _655,n)*ln2),("lzf",ratio(_798,n)*ln2),("lzma",ratio(
  _568,n)*ln2),("lzo",ratio(_700,n)*ln2),("snappy",ratio(
  _359,n)*ln2),("lz4",ratio(_766,n)*ln2),("zstd",ratio(
  _653,n)*ln2),("brotli",ratio(_343,n)*ln2),("deflate",
  ratio(_266,n)*ln2),("lzss",ratio(_638,n)*ln2),("lzw",
  ratio(_918(ids)["total"],n)*ln2),("lz77",ratio(_638,n)*ln2),(
  "adaptive_huffman",ratio(_288(ids),n)*ln2),("elias_delta",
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
  "huffman",huff_l*ln2),("shannon_length",_759*ln2),("fixed_length",
  fixed_l*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(l_ideal+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  _458*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",_934),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  _738),("perks",_376(freqs,ratio(1,v))[0]),("laplace",
  _376(freqs,1.0)[0]),("jeffreys",_376(freqs,0.5)[0]),(
  "wolpert_wolf",_376(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",nsb_raw(freqs)["primary"])]+ent_raw
 _612={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sd_bits=sd_b/ln2;entropy_comp=[]
 for label,val in ent_raw:
  val_b=val if label in _612 else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sd_bits)),r12(ratio(val_b-per_token,sd_bits))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in _943]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];_842=_778=cum_ent=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);_842+=ratio(count,v)
  _778+=ratio(k*count,n)
  _674=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);cum_ent+=_674
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  _847=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=_847
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   _842),r12(_778),r12(_674),r12(cum_ent),r12(_847),r12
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
 _799=(h_bits,per_token)
 _331=_397(x for x,f in freq.items()if f>=3);per_id=[]
 raw_tpt,raw_opt={},{}
 for ident in _331:
  f=freq[ident];p=ratio(f,n);_708= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;occ_ids=list(ids);occ_ids.remove(ident)
  _891=[x for x in ids if x!=ident]
  def leave(seq):
   _830=_491(seq)
   hb=(_116(_830)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(_504(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,_799):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,_823=leave(occ_ids);typ,_935=leave(_891)
  raw_tpt[ident]=_935[1]-_799[1];raw_opt[ident]=_823[1]-_799[1]
  _577=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(_708),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(_577),r12(ratio(_577,b_lz)))+occ+typ)
 if _331:
  _781=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  bands_e=[_397(x for x in _331 if test(raw_tpt[x]))for
   test in _781]
  _703=sorted(_331,key=lambda x:(-freq[x],repr(x)))
  _861=sorted(_331,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(raw_tpt[x]),r12(raw_opt[x])
    )
  eligible=(len(_331),stats4([raw_tpt[x]for x in _331]),
   stats4([raw_opt[x]for x in _331]),[(len(bd),bd)for bd in
   bands_e],[entry(x)for x in _703[:10]],[entry(x)for x in _861[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(_770(vals)),r12(pop_std(vals))]
  bands={"above_mean":_397(x for x,f in freq.items()if f*v>n),
   "at_mean":_397(x for x,f in freq.items()if f*v==n),
   "below_mean":_397(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"nonary":_313,"primary":r12(primary),
  "variants":variants,"entropy_comp":entropy_comp,"richness_comp":
  richness_comp,"shares":shares,"spectrum":spectrum,"eligible":eligible,
  "summary":summary,"bands":bands}
def _581(ids):
 freq=_491(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def _717():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def _506():
 out=[]
 for text in _717():
  out+=re.findall(r"closure_report identifier-nonary-escape",text,flags=
   re.IGNORECASE)
 return out
def _144():
 return sum(len(re.findall(r"identifier-nonary-escape",t,flags=re.
  IGNORECASE))for t in _717())
def test_closure_report_identifier_nonary_escape_total():
 ids=_109();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_closure_report_identifier_nonary_escape_maximum():
 ids=_109()
 assert max(_491(ids).values())==EXPECTED_MAX_FREQUENCY
 assert _318(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_closure_report_identifier_nonary_escape_minimum():
 ids=_109()
 assert min(_491(ids).values())==EXPECTED_MIN_FREQUENCY
 assert _318(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_closure_report_identifier_nonary_escape_plugin():
 profile=_199(_109())
 assert profile["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_closure_report_identifier_nonary_escape_primary():
 profile=_199(_109())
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
def test_closure_report_identifier_nonary_escape_prefix():
 rows=EXPECTED_NONARY[3];prim=EXPECTED_NONARY[0];assert rows[-1][0]==EXPECTED_TOTAL
 assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_closure_report_identifier_nonary_escape_variants():
 profile=_199(_109())
 assert profile["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==39
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_closure_report_identifier_nonary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_closure_report_identifier_nonary_escape_comp():
 profile=_199(_109())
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
def test_closure_report_identifier_nonary_escape_spectrum():
 profile=_199(_109())
 assert profile["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_closure_report_identifier_nonary_escape_eligible():
 profile=_199(_109())
 assert profile["eligible"]==EXPECTED_ELIGIBLE
def test_closure_report_identifier_nonary_escape_elig_ids():
 _880=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);_880+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(_880)==EXPECTED_ELIGIBLE[0]
 assert len(set(_880))==len(_880);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(_880);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_closure_report_identifier_nonary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 _890=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert _890==sorted(_890)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_closure_report_identifier_nonary_escape_summary():
 profile=_199(_109())
 assert profile["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_closure_report_identifier_nonary_escape_bands():
 profile=_199(_109());assert profile["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_closure_report_identifier_nonary_escape_top_shares():
 ids=_109();assert _581(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_closure_report_identifier_nonary_escape_top10():
 freq=_491(_109())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_closure_report_identifier_nonary_escape_bottom10():
 freq=_491(_109())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_closure_report_identifier_nonary_escape_dist():
 freq=_491(_109())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_closure_report_identifier_nonary_escape_probes():
 gamma=0.5772156649015328606;assert abs(digamma(1)+gamma)<1e-9
 assert abs(_939(1)-math.pi**2/6)<1e-9;assert _190(5)=="00101"
 assert _238(5)=="01101";assert _215(4)=="101000"
 assert _78(1)==[0];assert _78(2)==[1]
 assert _78(3)==[0,0];assert _78(4)==[1,0]
 assert _142(0)==8
 assert _203(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,0,0,-
  1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0),0,0),[])
 assert _203(b"\x00","primary",64,b"\r\n")[0]==b"\\9000"
 assert _203(b"Hello","primary",64,b"\r\n")[0]==b"\\9080\\9122\\9130"b"\\9130\\9133"
 assert _203(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\9000\\9313"
 assert _203(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]==b"\\90\\91\\911\\9313"
 assert _203(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert _203(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert _203(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert _203(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\9112\\9000"
 assert _65(b"\\9000\r\n","primary",64,b"\r\n",[5])==b"\x00"
 assert _65(b"\\9080\\9122\r\n","primary",64,b"\r\n",[10]
  )==b"He"
 assert _65(b"\\9313\r\n","primary",64,b"\r\n",[5])==b"\xff"
 assert _65(b"\\9314\r\n","primary",64,b"\r\n",[5])is None
 assert _65(b"\\9888\r\n","primary",64,b"\r\n",[5])is None
 assert _65(b"\\9009\r\n","primary",64,b"\r\n",[5])is None
 assert _65(b"\\9999\r\n","primary",64,b"\r\n",[5])is None
 assert _65(b"\\x000\r\n","primary",64,b"\r\n",[5])is None
 assert _65(b"9000\r\n","primary",64,b"\r\n",[4])is None
 assert _65(b"\\900\r\n","primary",64,b"\r\n",[4])is None
 assert _65(b"\\90\\91\\911\\9313\r\n","minimal",64,
  b"\r\n",[15])==b"\x00\x01\x0a\xff"
 assert _65(b"\\900\r\n","minimal",64,b"\r\n",[4])is None
 assert _65(b"\\8000\\8377\r\n","octesc",64,b"\r\n",[10])\
  ==b"\x00\xff"
 assert _65(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert _65(b"\\7000\\7513\r\n","septesc",64,b"\r\n",[10]
  )==b"\x00\xff"
 assert _65(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert _65(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert _65(b"\\t100111\r\n","ternesc",64,b"\r\n",[8])is None
 assert _203(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert _65(b"\\50000\\52010\r\n","quinesc",64,b"\r\n",[
  12])==b"\x00\xff"
 assert _203(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert _65(b"\\q0000\\q3333\r\n","quatesc",64,b"\r\n",[
  12])==b"\x00\xff"
 assert _65(b"Hi&<>$'\\9112\\9000\r\n","chrprint",64,
  b"\r\n",[17])==b"Hi&<>$'\\\x00"
 assert _65(b"\\9000 \r\n","primary",64,b"\r\n",[6])is None
 assert _65(b"\\9000\t\r\n","primary",64,b"\r\n",[6])is None
 assert _65(b"\xff\\9000\r\n","primary",64,b"\r\n",[6])is None
 _728=_203(b"foob","check",64,b"\r\n")
 _931=_65(_728[0]+b"\r\n","check",64,b"\r\n",[
  len(r)for r in _728[3]])
 assert _931[:4]==b"foob";assert len(_931)==8
 single=_504(["a","a","a","a","a"]);assert single["decode_ok"]is True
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
 pair=_504(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"];core=_504(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 _854=_504([f"x{i}"for i in range(70)]);assert _854["chunks"]==1
 assert _854["decode_ok"]is True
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
  assert _504(seq,**kw)["decode_ok"]is True,kw
 assert _377(seq)["decode_ok"]is True
 assert _141(seq)["decode_ok"]is True
 assert _398(seq)["decode_ok"]is True
 assert _567(seq)["decode_ok"]is True
 assert _595(seq)["decode_ok"]is True;assert js_core(seq)["decode_ok"]is True
 assert _849(seq)["decode_ok"]is True;assert _688(seq)["decode_ok"]is True
 assert _675(seq)["decode_ok"]is True;assert _828(seq)["decode_ok"]is True
 assert _513(seq)["decode_ok"]is True;assert _820(seq)["decode_ok"]is True
 assert _464(seq)["decode_ok"]is True
 assert _464(seq)["decode_ok"]is True
 assert _488(seq)["decode_ok"]is True;assert _922(seq)["decode_ok"]is True
 assert _950(seq)["decode_ok"]is True;assert _805(seq)["decode_ok"]is True
 assert _925(seq)["decode_ok"]is True;assert _937(seq)["decode_ok"]is True
 assert _817(seq)["decode_ok"]is True;assert ar_core(seq)["decode_ok"]is True
 assert _697(seq)["decode_ok"]is True
 assert _503(seq)["decode_ok"]is True;assert _893(seq)["decode_ok"]is True
 assert _673(seq)["decode_ok"]is True;assert _735(seq)["decode_ok"]is True
 assert xz_core(seq)["decode_ok"]is True;assert _624(seq)["decode_ok"]is True
 assert _886(seq)["decode_ok"]is True;assert _602(seq)["decode_ok"]is True
 assert _748(seq)["decode_ok"]is True;assert _877(seq)["decode_ok"]is True
 assert _677(seq)["decode_ok"]is True;assert _863(seq)["decode_ok"]is True
 assert _427(seq)["decode_ok"]is True;assert _879(seq)["decode_ok"]is True
 assert _715(seq)["decode_ok"]is True
 assert _420(seq)["decode_ok"]is True
 assert _412(seq)["decode_ok"]is True
 assert _743(seq)["decode_ok"]is True;assert ah_core(seq)["decode_ok"]is True
 assert _288(seq)==ah_core(seq)["total"];empty=_199([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["nonary"][3]==()
 _917=_199(["a"]*20);assert _917["eligible"][0]==1
 assert _917["plugin"][0]==0.0;assert _917["primary"]>0.0
 _800=["a","b","a","c","a","b"];mixed=_199(_800)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert pm_core(seq)["decode_ok"]is True
 assert _433(seq)["decode_ok"]is True
 assert _782(seq)["decode_ok"]is True;assert _755(seq)["decode_ok"]is True
 assert _540(seq)["decode_ok"]is True;assert _918(seq)["decode_ok"]is True
def test_closure_report_identifier_nonary_escape_first_last():
 ids=_109();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert _506()==EXPECTED_DOC_ANCHORS
 assert _144()==EXPECTED_DOC_OCCURRENCES
