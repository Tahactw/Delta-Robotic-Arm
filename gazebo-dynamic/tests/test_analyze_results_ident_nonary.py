"""Static parity contract (#8834): scripts/analyze_results.py identifier-nonary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_nonary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_nonary_expected import (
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
def _100():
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
def _468(ids):
 return Counter(ids)
def _325(ids,target):
 return sorted(x for x,f in _468(ids).items()if f==target)
def _792(vals):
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
 return(r12(mean_of(vals)),r12(_792(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def _125(freq):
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
def _915(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def nsb_raw(freqs,n=None,v=None,js=None,_692=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if _692 is None:
  _692=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,_692):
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
_459=0.5772156649015328606
def _136(k):
 _910=sum(1/j for j in range(1,k));psi_k= -_459+_910
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 _834=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*_834
def _127(freq):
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
def _161(ids):
 freq=_468(ids);n,v=len(ids),len(freq)
 _526=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 _519=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in _526],[(label,0.0)for label in
   _519],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=_125(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 panzeri=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+_136(f))for f in freq.
  values())
 _908=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=_908*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  _933=0.0
  for ident,f in freq.items():
   reduced=dict(freq);reduced[ident]-=1;_933+=(f/n)*_125(reduced)
  _729=n*h-(n-1)*_933
 else:
  _729=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 entropy=[("miller_madow",h+corr),("panzeri_treves",panzeri),(
  "grassberger",grassberger),("hausser_strimmer",_127(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",_729)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 s_abund=sum(1 for f in freq.values()if f>10)
 d2_rare=sum(1 for f in freq.values()if 2<=f<=10)
 _552=(s_abund+d2_rare/theta if theta>0 else float(v))
 if _908>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/_908*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/_908+v1/_908*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 _448=(v/_908 if _908>0 else float(v))
 _851=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",_552),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  _448),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return entropy,_851,sd_b
def _358(freqs,beta,n=None,v=None):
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
def _262(freqs,reserve):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or reserve>=1:
  return 0.0
 return-sum((1-reserve)*(f/n)*math.log((1-reserve)*(f/n))for f in freqs)
def wb_full(freqs,reserve,split):
 base=_262(freqs,reserve)
 if reserve>0 and split>0:
  return base+reserve*math.log(split/reserve)
 return base
def _630(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);reserve=v1/(n+v1)if n+v1>0 else 0.0
 return(_262(freqs,reserve),wb_full(freqs,reserve,v1),reserve)
def _577(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def _463(ps,qs):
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
def kn_qs(freqs,_850=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=_850*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-_850,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def _268(freq):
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
 _,_,_,_,c1,c2,c3=_268(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def _579(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return _577(qs),_577(qms),lam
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
def _549(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(_577(jm_qs(freqs)),_324(freq))
def _883(freq,_676=5,_850=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>_676 for f in freqs];denom_n=n if n_q is None else n_q
 qs=[(f-_850)/denom_n if s else 0.0 for f,s in zip(freqs,seen)]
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
 return{"h":_577(qs),"alpha":alpha,"r":reserve,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def _359(freq):
 raw=_883(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,_676=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>_676 for f in freqs];denom_n=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/denom_n if s and denom_n else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":_577(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def _567(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def _218(freq,kmax=10,_886=False,use_z=True,_499=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 _832=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(_832):
  q=_832[idx-1]if idx else 0;t=(_832[idx+1]if idx+1<len(_832)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in _832 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if _499 is not None:
  b=_499;a=mean_of([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if _886 else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=mean_of(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def _681(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sgt_raw(freq,kmax=10,_886=False,use_z=True,_499=None,
 reserve=None,_850="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=_218(freq,kmax=kmax,_886=
  _886,use_z=use_z,_499=_499)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if reserve is None else reserve
 def _889(k):
  if _850=="none":
   return float(k)
  if _850=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return _681(k,b)
 fstars=[_889(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":_577(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def _415(freq):
 raw=sgt_raw(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def _133(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def _378(weights):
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
def _52(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def _355(freq):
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
def _178(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=_378(freq);h_bits=_125(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def _278(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def _708(x):
 return math.ceil(math.log2(x))if x>1 else 0
def _588(seq):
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
def lz_bits(seq,_665=None):
 parse=_588(seq);v=(len(set(seq))if _665 is None else _665)
 literal=_708(max(v,1))
 bits=sum(_708(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=_708(max(parse["dict_size"],1))
 return parse,float(bits)
def lz_core(seq):
 n=len(seq);freq=_468(seq)
 h_bits=(_125(freq)/math.log(2)if n else 0.0);parse,bits=lz_bits(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def _617(x):
 return(1,x)if isinstance(x,str)else(0,x)
def _478(seq):
 sent="__sentinel__";present=set(seq)
 while sent in present:
  sent+="_"
 return sent
def _392(ranks):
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
def _73(ranks):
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
def _643(seq,alphabet):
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
def _836(seq,_303="first",_860=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=_617)
 if _303=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=_73([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=_478(seq);ext=seq+[sent]
  if _303=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=_392([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=runs_of(last)
 if _860 is not None:
  _352=list(_860)
 elif sent is not None:
  _352=[sent]+alphabet
 else:
  _352=alphabet
 mtf=_643(last,_352)
 h_mtf_bits=_63(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=_63(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 _701=[];idx=primary_index
 for _ in range(m):
  _701.append(last[idx]);idx=lf[idx]
 rebuilt=_701[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  rebuilt==ext,}
def _882(seq,_703=2,method="C",_601=True,_945=None):
 seq=list(seq);n=len(seq);v_final=len(set(seq))
 v_minus=(v_final if _945 is None else _945)
 contexts={o:{}for o in range(_703+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;_455=None
  for order in range(_703,-1,-1):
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
    prob*=factor;_455=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if _455 is None:
   _455= -1;prob*=(1/v_minus if v_minus>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(_455)
  if _601 or _455<0:
   top=_703
  else:
   top=_455
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   counter=contexts[order].setdefault(ctx,Counter());counter[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def _736(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def _903(seq,_690=2,alpha=0.5,prior=0.5,_615=None):
 seq=list(seq);n=len(seq);v_final=len(set(seq))
 v_alpha=(v_final if _615 is None else _615);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def node_of(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(_690,t)+1)]
  for ctx in path:
   node_of(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*v_alpha)if v_alpha>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  _438=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if v_alpha>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*v_alpha))
  _727=None;_687=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==_690:
    new_pw=node["log_pe"]
   else:
    if _727 is not None:
     node["sum_child"]+=(_687-_727)
    new_pw=_736(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;_727,_687=old_pw,new_pw
  delta=nodes[()]["log_pw"]-_438;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def _871(node,depth,_690=2,prior=0.5):
 if depth==_690:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def _474(seq,tie="min_repr",_575="overlap",_676=2,cap=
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
  if _575=="nonoverlap":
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
  if best<_676:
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
def _277(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return _277(a,rules)+_277(b,rules)
def _202(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=_474(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*_708(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def _869(seq,alpha0=0.5,_676=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def _740(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[_740(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  _72=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=_676 and(not guard or _72>st["tc"][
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
def _709(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def _346(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def _930(freq,m,alloc="primary"):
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
def _794(seq,m=None,alloc="primary",_213="asc",forward=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=_468(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if _213=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=_346(freq)
 q=_930(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 _734=(list(range(n))if forward else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in _734:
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
 stack=list(emitted);dstate=x_final;decoded=[];_914=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   _914[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=_914[slot]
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
 _932=list(reversed(seq))if forward else list(seq)
 decode_ok=bool(ok and decoded==_932)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":e_count,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":e_count-len
  (stack),"decoded":decoded}
def _323(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def _763(seq,table_l=None,alloc="primary",_213="asc",
 forward=False,end_state=None,_348=None,spread=2654435761):
 seq=list(seq);freq=_468(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if _213=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=_346(freq)
 q=_930(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=_323(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 _734=(list(range(n))if forward else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in _734:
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
 if _348 is None:
  _348=r_bits
 total_bits=float(_348+e_count)if n else 0.0;stack=list(emitted)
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
 _932=list(reversed(seq))if forward else list(seq)
 decode_ok=bool(ok and decoded==_932 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":e_count,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":e_count if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def _248(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def _289(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=_248(m)
 return q+1+(b-1 if rem<cutoff else b)
def _137(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=_248(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def _256(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return _346(freq)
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
def _508(ids,_767="freq_desc",fixed_m=None,unary="zeros_one"):
 ids=list(ids);freq=_468(ids);order=_256(ids,freq,_767)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if fixed_m is not None:
  m_star=fixed_m
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(_289(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[_289(r,m_star)for r in occ_ranks]
 codewords={x:_137(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=_248(m_star);ok=True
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
def _180(v):
 return 2*(v.bit_length()-1)+1
def _142(v):
 fl=v.bit_length()-1
 return _180(fl+1)+fl
def _143(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def _265(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def _188(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def _189(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return _188(fl+1)+suffix
def _239(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def _74(v):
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
def _199(v):
 return"0"*(v-1)+"1"
_444=(("delta",_189,_142),("gamma",
 _188,_180),("omega",_239,_143)
 ,("fibonacci",_74,_265),("unary",_199,
 lambda v:v))
def _307(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def _308(bits,pos):
 head,pos=_307(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def _282(bits,pos):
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
_240={"delta":_308,"gamma":_307,"omega":
 _282}
def _595(ids,_767="freq_desc",offset=0):
 ids=list(ids);freq=_468(ids);order=_256(ids,freq,_767)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in _444:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=_240[label](bits,pos)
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
def _658(freq,limit=10,_797=False,_926=False,
 _242=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else _708(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=_346(freq);rank={x:i for i,x in enumerate(asc)}
 def sym_key(x):
  return-rank[x]if _926 else rank[x]
 symbols=[(freq[x],0,sym_key(x),x)for x in asc]
 symbols.sort(key=lambda t:(t[0],t[1],t[2]))
 if _242:
  queue=sorted(symbols,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(symbols)
 for _level in range(used,1,-1):
  _808=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];_808.append((a[0]+b[0],1,len(_808),(a,b)))
  merged=symbols+_808
  merged.sort(key=lambda t:(t[0],-t[1]if _797 else t[1],t[2]));queue=merged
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
 ids=list(ids);freq=_468(ids)
 lengths,feasible,used=_658(freq,limit,**kw);codewords={}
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
_838="\uffffNYT"
def _824(counts,distinct,_543,_467,_288):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or _288 is not None:
   weight=counts.get(x,0)+(_288 or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if _467:
  heap.append((_543,0,_838,len(distinct),("leaf",_838)))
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
def _547(seq,bitstring,distinct,width,_618,_543,
 _609,_288):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  include=(_609 or _288 is not None or len(counts)<v)
  root,_paths,_depths=_824(counts,distinct,_543,include,
   _288)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==_838:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(_618):
    return False,pos,len(bitstring)-pos
   symbol=_618[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def ah_core(seq,_543=1.0,_609=False,_522="id_asc",
 _517=False,_252=False,_288=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if _517:
  width=_708(v+1)
 else:
  width=_708(v)
 if _522=="first":
  _618=[]
  for x in seq:
   if x not in _618:
    _618.append(x)
 else:
  _618=list(distinct)
 _809={x:i for i,x in enumerate(_618)};counts={};rows=[];_726=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  _473=x in counts;_312=counts.get(x,0)
  if _252:
   counts[x]=_312+1
  include=(_609 or _288 is not None or len(counts)<v)
  _root,paths,_depths=_824(counts,distinct,_543,include,
   _288)
  if _473:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if _288 is not None or _473 or _252:
   code=paths[x]
   if _473:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   _833=paths[_838];fixed=format(_809[x],"b").zfill(width)if width else""
   code=_833+fixed;split[0]+=len(_833);split[1]+=width
  if not _473:
   first_bits[x]=len(code)
  cum+=len(code);_726.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,_473,_312,code,len(code),cum))
  if not _252:
   counts[x]=_312+1
 bitstring="".join(_726)
 _298=(_609 or _288 is not None or len(counts)<v)
 _root,final_paths,final_depths=_824(counts,distinct,_543,
  _298,_288)
 if _252:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=_547(seq,bitstring,distinct,width,
   _618,_543,_609,_288)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def _270(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=_708(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;heapify=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,_838,v,nyt))
  heapify(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);_922=c1 or c2
   if _922:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    _922))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def _593(seq,i,window,max_len,overlap,_424):
 n=len(seq);_916,best_d=0,0;max_ell=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=max_ell if overlap else min(max_ell,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>_916 or(_424 and ell==_916 and ell>0):
   _916,best_d=ell,d
   if _916==max_ell and not _424:
    break
 return _916,best_d
def _711(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,_424=False,_342=True,_663=True,_273=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=_708(v)if v>1 else 0;_633=(1 if _342 else 0)+width
 _685=_708(window)if window>1 else 0
 _884=_708(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_d_next=_593(seq,i+1,window,max_len,overlap,_424
    )
   if _876>=ell+1:
    _367=True
  if _367:
   charge=_633;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if _663 else 0)+_685+_884);cum+=charge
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
def _360(seq,order):
 freq=_468(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return _346(freq)
def _639(codes,initial,offset=0,cap=None,_947=None,_542=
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
  out.extend(cur);skip=(_542 is not None and len(prev)>=_542)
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
def _878(seq,order="sorted",offset=0,cap=None,_947=None,
 _542=None,_604="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=_360(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if _542 is not None and len(w)>=_542:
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
  if _604=="fixed_final":
   width=_708(max(2,final_size))
  elif _604=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,_708(vv))
  elif _604=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,_708(next_at+1))
  else:
   width=max(1,_708(next_at))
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
 dec=_639([e[2]for e in emissions],initial,offset=offset,cap=cap,
  _947=_947,_542=_542)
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
 feasible=m<=(1<<limit);_621=limit if feasible else _708(m)
 order={x:i for i,x in enumerate(alphabet)}
 symbols=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(symbols)
 for _level in range(_621,1,-1):
  _808=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];_808.append((a[0]+b[0],1,len(_808),(a,b)))
  queue=sorted(symbols+_808,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def _537(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def _365(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,_424=False,header_mode="primary",_421=4,_929=15,
 _948=False,_578=False,_859=False,_315=False,
 _86=None):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _315:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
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
 if _859:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=_62(freq,alphabet,_929)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=_537(lengths,alphabet)
  _863={x:codes[x]for x in ll_alphabet if x in codes}
  _619={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if _948:
   w_ll=_708(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=_62(ll_freq,ll_alphabet,_929)
  if _578:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=_62(dist_freq,dist_alphabet,_929)
  _863=_537(ll_lengths,ll_alphabet)
  _619=_537(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif _859:
  header=3+_421*len(alphabet)
 else:
  _568=(len(ll_alphabet)if _86 is None else
   _86)
  header=(3+_421*_568+_421*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;_557=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   _557.append(_863[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);_557.append(_863[("len",ell)])
   _557.append(_619[arg])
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
 _557.append(_863[("eob",)]);bits="".join(_557)
 rev_ll={c:x for x,c in _863.items()}
 _848={c:x for x,c in _619.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in _848),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in _848:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=_848[hit_d]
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
def _167(seq,pos,_295,mode):
 if mode=="single":
  return 0
 if _295:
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
  if _295:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def _83(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def _452(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,_424=False,_382="primary",_761=4,_421=4
 ,header_mode="primary",_929=15,_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _315:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _329=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _693=pending[0][0]if pending else start
   _329.append((_693,list(pending),ell,arg));pending=[]
 if pending:
  _329.append((pending[0][0],list(pending),0,0))
 n_ctx=_83(_382);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};_295=True
 for _start,lits,_ell,_d in _329:
  for pos1,sym in lits:
   ctx=_167(seq,pos1-1,_295,_382);_295=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[_62(lit_freq[c],distinct,64 if _929 is
  None else _929)for c in range(n_ctx)]
 _669=[_537(lit_lengths[c],distinct)for c in range(n_ctx)]
 _782=sorted({(len(lits),ell)for _s,lits,ell,_d in _329})
 cmd_alphabet=_782+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in _329:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=_62(cmd_freq,cmd_alphabet,64 if _929 is
  None else _929)
 _700=_537(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(_761)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*_761;explicit=0;_328=[]
 for _s,_lits,ell,d in _329:
  if not ell:
   _328.append(None)
   continue
  if _761 and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;_328.append(sym)
  if _761:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:_761]
 dist_lengths=_62(dist_freq,dist_alphabet,64 if _929
  is None else _929)
 _619=_537(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+_421*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;_557=[]
 for idx,(start,lits,ell,d)in enumerate(_329,1):
  pair=(len(lits),ell);cmd_len=cmd_lengths[pair];_557.append(_700[pair])
  _811=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   _811.append(ln);_557.append(_669[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  _841=0
  if ell:
   sym_d=_328[idx-1];_841=dist_lengths[sym_d]
   _557.append(_619[sym_d]);_613=start+len(lits)
   for j in range(ell):
    allocated[_613-1+j]+=(cmd_len+_841)/ell
    covered_counts[seq[_613-1+j]]+=1
  charge=cmd_len+sum(_811)+_841;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),cmd_len,
   _841,tuple(_811),sum(_811),charge,payload))
  _375=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);_375+=seq[cs-1:cs-1+ell]
  for x in set(_375):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 _557.append(_700[("eob",)]);bits="".join(_557)
 rev_cmd={c:x for x,c in _700.items()}
 rev_lit=[{c:x for x,c in codes.items()}for codes in _669]
 _848={c:x for x,c in _619.items()}
 max_cmd=max((len(c)for c in rev_cmd),default=0)
 max_lit=[max((len(c)for c in rev),default=0)for rev in rev_lit]
 _814=max((len(c)for c in _848),default=0)
 def _918(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;_837=[];_84=True
 while True:
  sym,pos2=_918(rev_cmd,pos,max_cmd)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if _382=="single":
    ctx=0
   elif _84:
    base=0;ctx=(2*base+(len(decoded)%2)if _382=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if _382=="primary":
     ctx=base
    elif _382=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   _84=False;lit,pos2=_918(rev_lit[ctx],pos,max_lit[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=_918(_848,pos,_814)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(_837):
     ok=False
     break
    d=_837[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if _761:
    _837=[d]+[x for x in _837 if x!=d];_837=_837[:_761]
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
def _546(weights,alphabet,table_l):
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
def _796(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,_424=False,_761=3,fse_l=4096,_374="fse",
 _421=4,header_mode="primary",_929=15,_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if _315:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _864=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _668=pending[0][0]if pending else start
   _864.append((_668,list(pending),ell,arg));pending=[]
 if pending:
  _864.append((pending[0][0],list(pending),0,0))
 _309=[];_485=[]
 for _s,lits,_ell,_d in _864:
  for pos1,sym in lits:
   _309.append(pos1);_485.append(sym)
 lit_n=len(_485);lit_freq=Counter(_485);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=_546(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,64 if _929 is
   None else _929)
  for pos1,sym in zip(_309,_485):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  _460=list(_485);fse_ok=True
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
   x=_485[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[_309[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;_460=[]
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
   _460.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and _460==_485 and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in _864})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in _864);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in _864 if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in _864 if ell);ring=[]
 ring_hits=[0]*_761;explicit=0;repeat_n=0;_532=[]
 for _s,_lits,ell,d in _864:
  if not ell:
   _532.append(None)
   continue
  if _761 and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  _532.append(sym)
  if _761:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:_761]
 _548={s for s in _532 if s}
 of_alphabet=([("R",k+1)for k in range(_761)if("R",k+1)in _548
  ]+sorted((s for s in _548 if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in _532 if s)
 limit=64 if _929 is None else _929
 ll_lengths=_62(ll_freq,ll_alphabet,limit)
 ml_lengths=_62(ml_freq,ml_alphabet,limit)
 of_lengths=_62(of_freq,of_alphabet,limit)
 _863=_537(ll_lengths,ll_alphabet)
 _920=_537(ml_lengths,ml_alphabet)
 _839=_537(of_lengths,of_alphabet)
 _107=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+_421*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*_107)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _939=0;_600=0;_557=[];_449=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(_864,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=_532[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+_449
  if ell:
   _613=start+ll
   for j in range(ell):
    allocated[_613-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[_613-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;_600+=charge
  _939+=ll_len+ml_len+of_len;_557.append(_863[ll])
  if ell:
   _557.append(_920[ell]);_557.append(_839[of_sym])
  _624=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,_624,lit_nb,ll_len,ml_len,
   of_len,charge,_600))
  _375=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;_375+=seq[cs-1:cs-1+ell]
  for x in set(_375):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];_939+=eob_len;_557.append(_863[("eob",)])
 bits="".join(_557);payload=lit_bits+_939
 rev_ll={c:x for x,c in _863.items()};rev_ml={c:x for x,c in _920.items()}
 rev_of={c:x for x,c in _839.items()}
 def _918(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];_745=list(_460);pos=0;ok=fse_ok;_837=[]
 while ok:
  sym,pos2=_918(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(_745):
   ok=False
   break
  decoded.extend(_745[:ll]);_745=_745[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=_918(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=_918(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(_837):
    ok=False
    break
   d=_837[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if _761:
   _837=[d]+[x for x in _837 if x!=d];_837=_837[:_761]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not _745 and pos==_939==len(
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
def _943(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,_424=False,_310=16,_374="fixed",_625=
 8,header_mode="primary",_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 width_v=max(1,_708(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _315:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _864=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   _668=pending[0][0]if pending else start
   _864.append((_668,list(pending),ell,arg));pending=[]
 if pending:
  _864.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _864 for _p,sym in lits)
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _698(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_600=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(_864,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*_698(ll);ml_ext=8*_698(ell-4)if ell else 0
  _866=_310 if ell else 0
  charge=(_625+ll_ext+ml_ext+_866+lit_bits);_600+=charge
  split["token"]+=_625;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=_866;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   _613=start+ll;per=(_625+ll_ext+ml_ext+_866)/ell
   for j in range(ell):
    allocated[_613-1+j]+=per;covered_counts[seq[_613-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,_625,lit_bits,ll_ext,ml_ext,
   _866,charge,_600))
  _375=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;_375+=seq[cs-1:cs-1+ell]
  for x in set(_375):
   covering_counts[x]+=1
 payload=_600;decoded=[]
 _745=[sym for _s,lits,_e,_d in _864 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _864:
  ll=len(lits)
  if ll>len(_745):
   ok=False
   break
  decoded.extend(_745[:ll]);_745=_745[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not _745)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _491(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,_424=False,_781="cheapest",_374="fixed",
 _255="primary",_858="primary",_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 width_v=max(1,_708(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _315:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _801=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   if pending:
    _801.append((pending[0][0],list(pending),0,0));pending=[]
   _801.append((start,[],ell,arg))
 if pending:
  _801.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _801 for _p,sym in lits)
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _776(ll):
  if _858=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def _507(ell,d):
  if _781=="copy2":
   return 24,"copy_2"
  if _781=="copy4":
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
 _600=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(_801,1):
  if lits:
   ll=len(lits);tag=8*_776(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;_600+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    _600))
   _375=[sym for _p,sym in lits]
  else:
   charge,label=_507(ell,d);_600+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,_600))
   _375=seq[start-1:start-1+ell]
  for x in set(_375):
   covering_counts[x]+=1
 payload=_600;decoded=[]
 _745=[sym for _s,lits,_e,_d in _801 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _801:
  ll=len(lits)
  if ll>len(_745):
   ok=False
   break
  decoded.extend(_745[:ll]);_745=_745[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not _745)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _935(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,_424=False,_781="cheapest",_374="fixed",
 header_mode="primary",_858="primary",_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 width_v=max(1,_708(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _315:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 _801=[];pending=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   pending.append((start,arg))
  else:
   if pending:
    _801.append((pending[0][0],list(pending),0,0));pending=[]
   _801.append((start,[],ell,arg))
 if pending:
  _801.append((pending[0][0],list(pending),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in _801 for _p,sym in lits)
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def _776(ll):
  if _858=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def _507(ell,d):
  if _781=="medium":
   return 24,"medium_copy"
  if _781=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 _545=0
 if header_mode!="excluded":
  _545=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _600=0
 split={"header":_545//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":_545//2}
 for idx,(start,lits,ell,d)in enumerate(_801,1):
  if lits:
   ll=len(lits);tag=8*_776(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;_600+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    _600))
   _375=[sym for _p,sym in lits]
  else:
   charge,label=_507(ell,d);_600+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,_600))
   _375=seq[start-1:start-1+ell]
  for x in set(_375):
   covering_counts[x]+=1
 payload=_600;decoded=[]
 _745=[sym for _s,lits,_e,_d in _801 for _p,sym in lits];ok=True
 for _start,lits,ell,d in _801:
  ll=len(lits)
  if ll>len(_745):
   ok=False
   break
  decoded.extend(_745[:ll]);_745=_745[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=_545+payload;ok=bool(ok and decoded==seq and not _745)
 return{"total":total,"header":_545,"preamble":_545,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def _800(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,_424=False,_847=4,_374="fixed",header_mode=
 "primary",_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 width_v=max(1,_708(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _315:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
    _367=True
  if _367:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;_590=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _600=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];_675= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;_375=[arg]
  else:
   d=arg;_899=_708(ell)
   if _847>0 and d in ring:
    _675=ring.index(d);charge=4+_899;split["rep_match"]+=charge
   else:
    _675= -1;charge=20+_899;split["explicit_match"]+=charge
   if _847>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[_847:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   _375=seq[start-1:start-1+ell]
  _600+=charge
  elements.append((idx,kind,start,ell,d,_675,charge,_600))
  for x in set(_375):
   covering_counts[x]+=1
 payload=_600;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=_590+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":_590,"preamble":_590,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def _835(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,_424=False,run_cap=32,_374="fixed",header_mode=
 "primary",_676=8,_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 width_v=max(1,_708(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _315:
   raw.append(("literal",i));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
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
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_600=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;_319=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+_319;split["control"]+=8;split["literal_payload"]+=_319
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   _375=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,_600+charge))
  else:
   _k,start,d,ell=item
   if ell<=_676:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _375=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,_600+charge))
  _600+=charge
  for x in set(_375):
   covering_counts[x]+=1
 payload=_600;decoded=[];ok=True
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
def _774(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,_424=False,block=8,_374="fixed",header_mode=
 "primary",match_charge=16,_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 width_v=max(1,_708(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _315:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
    _367=True
  if _367:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;items_n=len(raw)
 blocks=(items_n+block-1)//block if items_n else 0;full_blocks=items_n//block
 partial_items=items_n%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();_600=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  _456=block if idx<=full_blocks*block else partial_items
  _587=8.0/_456 if _456 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+_587
   allocated[start]+=charge;_375=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_587;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _375=seq[start:start+ell]
  _600+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),_600 if _600!=int(_600)else int(
   _600)))
  for x in set(_375):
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
def _749(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,_424=False,block=8,_374="fixed",header_mode=
 "primary",match_charge=16,_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 width_v=max(1,_708(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if _315:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=_593(seq,i,window,max_len,overlap,_424)
  _367=ell<min_match
  if lazy and not _367 and i+1<n:
   _876,_dn=_593(seq,i+1,window,max_len,overlap,_424)
   if _876>=ell+1:
    _367=True
  if _367:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;items_n=len(raw)
 blocks=(items_n+block-1)//block if items_n else 0;full_blocks=items_n//block
 partial_items=items_n%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();_600=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  _456=block if idx<=full_blocks*block else partial_items
  _587=8.0/_456 if _456 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+_587
   allocated[start]+=charge;_375=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_587;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _375=seq[start:start+ell]
  _600+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),_600 if _600!=int(_600)else int(
   _600)))
  for x in set(_375):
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
def _314(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def _550(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,_424=False,block=8,_374="fixed",header_mode=
 "primary",match_charge=16,_315=False,_102=None):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 width_v=max(1,_708(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if _315:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=_102 if _102 else _314(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=_593(chunk,i,eff_w,cap,overlap,_424);_367=ell<min_match
   if lazy and not _367 and i+1<len(chunk):
    lb2=_102 if _102 else _314(i+1)
    _876,_dn=_593(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,_424)
    if _876>=ell+1:
     _367=True
   if _367:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if _374=="huffman":
  lit_lengths=_62(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 _181=[0]*len(chunks)
 for item in raw:
  _181[item[0]]+=1
 blocks=sum((c+block-1)//block for c in _181)
 full_blocks=sum(c//block for c in _181)
 partial_blocks=sum(1 for c in _181 if c%block)
 partial_items=_181[-1]%block if _181 else 0;_852=Counter()
 _439=[];_561=[]
 for item in raw:
  ci=item[0];_387=_852[ci];_852[ci]+=1;bi=_387//block
  _561.append((ci,bi))
 _470=Counter(_561);block_starts=[];_476=set()
 for item,key in zip(raw,_561):
  if key not in _476:
   _476.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 _600=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 _224=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  _587=8.0/_470[_561[idx-1]]
  _361=(16.0/_181[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+_587+_361;allocated[start]+=charge
   _375=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+_587+_361
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _375=seq[start:start+ell]
  _224[ci]+=base;_600+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),_600 if _600!=int(_600)else
   int(_600)))
  for x in set(_375):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  cblocks=(_181[ci]+block-1)//block
  _224[ci]+=8*cblocks+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),_181[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),_224[ci])for ci in range(len(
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
def _723(of,ring,_504):
 if _504 and of in ring:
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
 if _504:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def _862(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,_424=False,_504=True,_374=
 "huffman",header_mode="primary",_636=0,_315=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 _809={x:i for i,x in enumerate(distinct)}
 width_v=max(1,_708(v))if v>1 else 1
 _607=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(_607):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if _315:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,_809[block[i]],None
     ))
    i+=1
    continue
   ell,d=_593(block,i,window,max_len,overlap,_424)
   _367=ell<min_match
   if lazy and not _367 and i+1<len(block):
    _876,_dn=_593(block,i+1,window,max_len,overlap,_424)
    if _876>=ell+1:
     _367=True
   if _367:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,_809[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=_723(d,ring,_504);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 _164=[0]*len(_607)
 for item in raw:
  _164[item[0]]+=1
 _357=[];_214=[];block_headers=[]
 for bi in range(len(_607)):
  items=[r for r in raw if r[0]==bi];_748=Counter(r[9]for r in items)
  _849=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=_378(_748);ll,_,_=_378(_849)
  _357.append(ml);_214.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   _748)+4*len(_849))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();_600=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 _226=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and _374=="fixed":
   _710=width_v
  else:
   _710=_357[bi][sym]
  _500=_214[bi][ls]if ls is not None else 0
  _614=extra+(_636 if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=_710;split["length_tree"]+=_500
  split["extra_offset"]+=_614;_429=_710+_500+_614
  element_bases.append(_429)
  _361=(block_headers[bi]/_164[bi]if _164[
   bi]else 0.0)
  charge=_429+_361
  if kind=="literal":
   allocated[start]+=charge;_375=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   _375=seq[start:start+ell]
  _226[bi]+=_429;_600+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),_600 if _600!=int(
   _600)else int(_600)))
  for x in set(_375):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(_607):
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
     if _504:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if _504:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),_164[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),_226[bi])for bi in range(len(
  _607)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(_607),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in _357),"length_distinct":sum(
  len(x)for x in _214),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def _77(run_len):
 bits=bin(run_len+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def _540(seq,block_size=4096,use_bwt=True,use_mtf=True,use_rle=True
 ,_232=False,group_size=50,header_mode="primary",_480=
 False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq))
 _607=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];mtf_all=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];_339=0;_600=0.0;decoded=[];ok=True
 for bi,block in enumerate(_607):
  base=bi*block_size;_234=_346(set(block));sent=_478(block)
  if _232:
   alphabet=[sent]+_234
  else:
   alphabet=_234+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if use_bwt:
   ext=block+[sent];order=_73([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   _511=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   _511=[base+j for j in range(len(block))]
  if use_mtf:
   mtf=_643(last,alphabet)
  else:
   mtf=[]
  mtf_all.extend(mtf)
  _144=([ln for val,ln in runs_of(mtf)if val==0]if use_mtf
   else[])
  zero_runs.extend(_144);coded=[]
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
   eob=a_size+1;_524=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;_524=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if _480:
   width=max(1,_708(_524))if _524>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    _524)}
   _580=0
  else:
   lengths=_62(freq,list(range(_524)),20);_580=5
   _917=lengths[0]
   for sym in range(_524):
    _580+=1+2*abs(lengths[sym]-_917);_917=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(_524))
  groups= -(-len(coded)//group_size);_339+=groups;_249=3+15+groups
  _492=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  _569=sum(lengths[sym]for sym,_k,_c in coded)
  _872=(_492+_249+_580);block_headers.append(_492)
  block_overheads.append(_872);split["block_header"]+=_492
  split["selector"]+=_249;split["table_header"]+=_580
  split["coded"]+=_569
  per_block.append((bi,len(block),a_size,primary_index,len(
   _144),len(coded),groups,_872+_569))
  spread=(_872+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+_872/len(coded);_600+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),_600 if _600!=int(_600)else
    int(_600)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);_769=set()
   for j in cover:
    pos=_511[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;_769.add(seq[pos])
   for x in _769:
    covering_counts[x]+=1
  if use_mtf:
   for j,v in enumerate(mtf):
    if v==0 and _511[j]is not None:
     covered_counts[seq[_511[j]]]+=1
  symbols=[sym for sym,_k,_c in coded]
  if _480:
   bitstr="".join(format(sym,"b").zfill(width)for sym in symbols)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=_537(lengths,list(range(_524)))
   bitstr="".join(codes[sym]for sym in symbols)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=symbols or consumed!=_569:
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
   lst=list(alphabet);_897=[]
   for idx in mtf_out:
    x=lst[idx];_897.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   _897=[alphabet[sym]for sym in got if sym!=eob]
  if use_bwt:
   starts={}
   for pos,x in enumerate(sorted(_897,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in _897:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   _701=[];idx=primary_index
   for _ in range(len(_897)):
    _701.append(_897[idx]);idx=lf[idx]
   rebuilt=_701[::-1];_716=rebuilt[:-1]
   if rebuilt!=ext:
    ok=False
  else:
   _716=_897
  if _716!=block:
   ok=False
  decoded.extend(_716)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(_607),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":mtf_all,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":_339,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def _173(value):
 return 8*(-(-max(1,value.bit_length())//7))
def xz_core(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,_424=False,_847=4,_110=
 False,_87=True,_664="choice",container_mode=
 "primary",_285=2):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 wlit=max(1,_708(v))if v else 0
 _576=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;_600=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(_576):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=_593(chunk,i,window,max_len,overlap,_424)
   _367=ell<min_match
   if lazy and not _367 and i+1<m:
    _876,_dn=_593(chunk,i+1,window,max_len,overlap,_424)
    if _876>=ell+1:
     _367=True
   if _367:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];_625=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=_285+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    _899=_708(ell)
    if _847>0 and arg in ring:
     slot=ring.index(arg);charge=4+_899;tkind="rep_match"
    else:
     slot= -1;charge=20+_899;tkind="explicit_match"
    if _847>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[_847:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   _625+=charge
  props=8 if(_87 or ci==0)else 0;_520=40+props
  _390=_625+32;_293=24;_223=m*wlit
  if _664=="uncompressed":
   choice="uncompressed"
  elif _664=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if _520+_390<=_293+
    _223 else"uncompressed")
  if _110 or ci==0:
   reset="dict+state+props"
  elif _87:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   _492=_520;_319=_390
  else:
   _492=_293;_319=_223;reset="uncompressed"
  chunk_headers+=_492;chunk_payloads+=_319
  savings=(_293+_223-_492-_319)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   _492,_319,savings))
  counts[choice+"_chunk"]+=1;spread=_492/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   _638=32/m
   for t in range(m):
    allocated[base+t]+=_638
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;_600+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,_600))
    element_bases.append(charge);_375=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(_375):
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
   _600+=_319
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    _319,_600))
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
 _662=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+_662)//8
  )
 varints=(_173(1),_173(unpadded),_173(n)
  )
 _787=8+sum(varints);_558=_787+(-_787)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":_662,"index":_558,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(_576),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
_183=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
_172=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
_170=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
_123=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def _120(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(_183)-1):
  if _183[idx]<=ml<_183[idx+1]:
   return(257+idx,_183[idx],_172[idx])
 return 285,258,0
def _89(of):
 of=min(max(of,1),32768)
 for idx in range(len(_170)-1):
  if _170[idx]<=of<_170[idx+1]:
   return(idx,_170[idx],_123[idx])
 return(29,_170[29],_123[29])
def _764(lengths):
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
def _694(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_424=False,_563="dynamic",container_mode="primary",
 _481=None,_93=0):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 wlit=max(1,_708(v))if v else 0
 if _481:
  chunks=[seq[i:i+_481]for i in range(0,n,_481)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 _600=0;decoded=[];ok=True;_830=tuple(0 for _ in range(286))
 _551=tuple(0 for _ in range(30));_817=tuple(0 for _ in range(19))
 _747=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_481 if _481 else 0);m=len(chunk)
  _198=_346(set(chunk))
  sym_of={x:i for i,x in enumerate(_198)};raw=[]
  if _563=="stored":
   raw=[]
  elif _563=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_593(chunk,i,window,max_len,overlap,_424);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _876,_dn=_593(chunk,i+1,window,max_len,overlap,_424
      )
     if _876>=ell+1:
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
    ll_freq[_120(ell)[0]]+=1;dist_freq[_89(arg)[0]]+=1
  if _563!="stored":
   ll_freq[256]+=1
  if _563 in("dynamic","static"):
   _397=_62(ll_freq,list(range(286)),15)
   _229=_62(dist_freq,list(range(30)),15)
  elif _563=="fixed":
   _397={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _229={x:5 for x in range(30)}
  else:
   _397={x:0 for x in range(286)};_229={x:0 for x in range(30)}
  ll_list=[_397[x]for x in range(286)]
  _772=[_229[x]for x in range(30)]
  if _563 in("dynamic","static"):
   rle=_764(ll_list+_772);cl_freq=Counter(sym for sym,_t,_e in rle)
   _318=_62(cl_freq,list(range(19)),7)
   table=sum(_318[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _563=="fixed":
   rle=[];_318={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_318={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _830=tuple(ll_list);_551=tuple(_772)
   _817=tuple(_318[x]for x in range(19));_747=list(rle)
  _625=0;_623=0;_356=0
  if _563=="stored":
   _625=m*wlit;_600+=_625
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_625,
    _600))
   element_bases.append(_625)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_397[sym_of[arg]];_623+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_120(ell);dsym,_db,dextra=_89(arg)
     charge=(_397[lsym]+lextra+_229[dsym]+dextra);_356+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _375=chunk[start:start+ell]
     for x in set(_375):
      covering_counts[x]+=1
     for x in _375:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _625+=charge;_600+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _600))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _822=(0 if _563=="stored"else _397[256])
  if _563!="stored":
   _600+=_822
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_822,
    _600))
   element_bases.append(_822);counts["eob"]+=1
  if _563=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_625+_822))%8
  gzip_header=80+_93;trailer=64;_269=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   _269=0
  _386=(gzip_header+block_header+_269+_625+
   _822+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=_269;split["tokens"]+=_625;split["eob"]+=_822
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,_623+_356,_623,_356
   ,gzip_header,block_header,_269,_625,_822,padding,
   trailer,_386))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_830
  ,"dist_lengths":_551,"cl_lengths":_817,"rle":_747,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def _702(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_424=False,_563="dynamic",container_mode="primary",
 _481=None,_93=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 wlit=max(1,_708(v))if v else 0
 if _481:
  chunks=[seq[i:i+_481]for i in range(0,n,_481)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 _600=0;decoded=[];ok=True;_830=tuple(0 for _ in range(286))
 _551=tuple(0 for _ in range(30));_817=tuple(0 for _ in range(19))
 _747=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_481 if _481 else 0);m=len(chunk)
  _198=_346(set(chunk))
  sym_of={x:i for i,x in enumerate(_198)};raw=[]
  if _563=="stored":
   raw=[]
  elif _563=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_593(chunk,i,window,max_len,overlap,_424);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _876,_dn=_593(chunk,i+1,window,max_len,overlap,_424
      )
     if _876>=ell+1:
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
    ll_freq[_120(ell)[0]]+=1;dist_freq[_89(arg)[0]]+=1
  if _563!="stored":
   ll_freq[256]+=1
  if _563 in("dynamic","static"):
   _397=_62(ll_freq,list(range(286)),15)
   _229=_62(dist_freq,list(range(30)),15)
  elif _563=="fixed":
   _397={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _229={x:5 for x in range(30)}
  else:
   _397={x:0 for x in range(286)};_229={x:0 for x in range(30)}
  ll_list=[_397[x]for x in range(286)]
  _772=[_229[x]for x in range(30)]
  if _563 in("dynamic","static"):
   rle=_764(ll_list+_772);cl_freq=Counter(sym for sym,_t,_e in rle)
   _318=_62(cl_freq,list(range(19)),7)
   table=sum(_318[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _563=="fixed":
   rle=[];_318={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_318={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _830=tuple(ll_list);_551=tuple(_772)
   _817=tuple(_318[x]for x in range(19));_747=list(rle)
  _625=0;_623=0;_356=0
  if _563=="stored":
   _625=m*wlit;_600+=_625
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_625,
    _600))
   element_bases.append(_625)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_397[sym_of[arg]];_623+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_120(ell);dsym,_db,dextra=_89(arg)
     charge=(_397[lsym]+lextra+_229[dsym]+dextra);_356+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _375=chunk[start:start+ell]
     for x in set(_375):
      covering_counts[x]+=1
     for x in _375:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _625+=charge;_600+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _600))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _822=(0 if _563=="stored"else _397[256])
  if _563!="stored":
   _600+=_822
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_822,
    _600))
   element_bases.append(_822);counts["eob"]+=1
  if _563=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_625+_822))%8
  zlib_header=16+_93;trailer=32;_269=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   _269=0
  _386=(zlib_header+block_header+_269+_625+
   _822+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=_269;split["tokens"]+=_625;split["eob"]+=_822
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,_623+_356,_623,_356
   ,zlib_header,block_header,_269,_625,_822,padding,
   trailer,_386))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_830
  ,"dist_lengths":_551,"cl_lengths":_817,"rle":_747,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def _892(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,_424=False,_563="dynamic",container_mode="primary",
 _481=None,_93=0):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 wlit=max(1,_708(v))if v else 0
 if _481:
  chunks=[seq[i:i+_481]for i in range(0,n,_481)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 _600=0;decoded=[];ok=True;_830=tuple(0 for _ in range(286))
 _551=tuple(0 for _ in range(30));_817=tuple(0 for _ in range(19))
 _747=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*_481 if _481 else 0);m=len(chunk)
  _198=_346(set(chunk))
  sym_of={x:i for i,x in enumerate(_198)};raw=[]
  if _563=="stored":
   raw=[]
  elif _563=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=_593(chunk,i,window,max_len,overlap,_424);emit=ell<min_match
    if lazy and not emit and i+1<m:
     _876,_dn=_593(chunk,i+1,window,max_len,overlap,_424
      )
     if _876>=ell+1:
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
    ll_freq[_120(ell)[0]]+=1;dist_freq[_89(arg)[0]]+=1
  if _563!="stored":
   ll_freq[256]+=1
  if _563 in("dynamic","static"):
   _397=_62(ll_freq,list(range(286)),15)
   _229=_62(dist_freq,list(range(30)),15)
  elif _563=="fixed":
   _397={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   _229={x:5 for x in range(30)}
  else:
   _397={x:0 for x in range(286)};_229={x:0 for x in range(30)}
  ll_list=[_397[x]for x in range(286)]
  _772=[_229[x]for x in range(30)]
  if _563 in("dynamic","static"):
   rle=_764(ll_list+_772);cl_freq=Counter(sym for sym,_t,_e in rle)
   _318=_62(cl_freq,list(range(19)),7)
   table=sum(_318[sym]+extra for sym,_t,extra in rle);block_header=74
  elif _563=="fixed":
   rle=[];_318={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];_318={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   _830=tuple(ll_list);_551=tuple(_772)
   _817=tuple(_318[x]for x in range(19));_747=list(rle)
  _625=0;_623=0;_356=0
  if _563=="stored":
   _625=m*wlit;_600+=_625
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,_625,
    _600))
   element_bases.append(_625)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=_397[sym_of[arg]];_623+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=_120(ell);dsym,_db,dextra=_89(arg)
     charge=(_397[lsym]+lextra+_229[dsym]+dextra);_356+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     _375=chunk[start:start+ell]
     for x in set(_375):
      covering_counts[x]+=1
     for x in _375:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    _625+=charge;_600+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     _600))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  _822=(0 if _563=="stored"else _397[256])
  if _563!="stored":
   _600+=_822
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,_822,
    _600))
   element_bases.append(_822);counts["eob"]+=1
  if _563=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+_625+_822))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=_93 if mi==0 else 0;_269=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   _269=0
  _386=(local_header+central_directory+eocd+extra+block_header+
   _269+_625+_822+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=_269;split["tokens"]+=_625;split["eob"]+=_822
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,_623+_356,_623,_356
   ,local_header,block_header,_269,_625,_822,padding,
   central_directory,eocd,extra,_386))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":_830
  ,"dist_lengths":_551,"cl_lengths":_817,"rle":_747,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if _563=="stored"else 8)}
_496=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def _440(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(_496,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def _296(header):
 return sum(header)
def _923(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",_528=None):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if _528:
  chunks=[seq[i:i+_528]for i in range(0,n,_528)]or[[]]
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
 _245=0;_510=0
 if fmt in("pax","longname"):
  _245=1;_510=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _159=0;_274=0;_184=0;_492=0;_141=0
 _600=0;decoded=[];ok=True;_370=None;_642=0;_827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   _927=m*wlit;data_bytes=dict_bytes+(_927+7)//8;data_bits=_927
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  _349=((data_bytes+511)//512)*512 if data_bytes else 0
  _667=_349-data_bytes
  hdr=_440(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   _370=hdr;_642=data_bytes
  _492+=4096;_141+=8*_349;_159+=data_bits
  _274+=byte_pad;_184+=_667;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=_349//512
  _696.append((ei,m,fmt,data_mode,m,4096,8*_349,8*_667+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   _600+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _854=8*512*end_blocks
 subtotal_bytes=512*_245+(512 if _245 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in _696)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 _494=8*record_bytes;_614=8*_510;_756=len(chunks)
 split={"header_name":800*_756,"header_rest":3296*_756,
  "extra_entry":_614,"data_bits":_159,"dictionary":8*
  dict_bytes*_756 if data_mode=="dictionary"else 0,"byte_padding":
  _274,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in _696)),"end_blocks":_854,"record_padding":
  _494}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=_159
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
 checksum=_296(_370)if _370 else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":_756,
  "chunk_size":_528 or 0,"window":blocking,"per_chunk":tuple(
  _696),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":_141,"packed_bytes":
  _141//8,"metadata":{"bytes":total_bytes,"pack":_756,
  "unpack":end_blocks,"files":_756+_245,"name_bytes":len(
  name)},"lit_bits":_159,"rep_bits":_274,"exp_bits":
  split["block_padding"],"uncomp_bits":_494,"files":_756+
  _245,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":_642,
  "data_blocks_bytes":((_642+511)//512)*512 if _642 else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
_407=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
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
def _680(fmt,_584,_818):
 total=_584+_818+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def _228(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def _688(seq,fmt="newc",trailer=True,archive_block=512,_707=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 _528=None):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if _528:
  chunks=[seq[i:i+_528]for i in range(0,n,_528)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  name=b"x"
 elif _707=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _159=0;_274=0;_600=0;decoded=[];ok=True;_827=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 _654=();_642=0;_441=0;_235=0;subtotal_bytes=0
 def _510(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def _670(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=_510(kind)
  hdr,_vals=_403(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=_680(fmt,len(hdr),len(ename));dpad=_228(fmt,len(edata))
  total_b=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*total_b
  subtotal_bytes+=total_b;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  _670(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  npad=_680(fmt,len(hdr),len(name));dpad=_228(fmt,data_bytes)
  if ei==0:
   _654=vals;_642=data_bytes;_441=check;_235=dpad
  magic_b=6 if fmt!="binary"else 2;split["header_magic"]+=8*magic_b
  split["header_fields"]+=8*(len(hdr)-magic_b);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  _425=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=_425
  _159+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _696.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 if extra_entry=="hardlink":
  _670("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=_403(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=_680(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  _454=(-subtotal_bytes)%archive_block
 else:
  _454=0
 split["archive_padding"]=8*_454;total=sum(split.values())
 _319=_159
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
 ok=bool(ok and decoded==seq);_756=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _756,"chunk_size":_528 or 0,"window":archive_block,
  "per_chunk":tuple(_696),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(_642+_235),
  "packed_bytes":_642+_235,"metadata":{"bytes":
  total_bytes,"pack":_756,"unpack":1 if trailer else 0,"files":
  _756+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":_159,"rep_bits":_274,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  _756+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":_441,"check_hex":"%08x"%_441,
  "data_bytes":_642,"data_padded_bytes":_642+_235,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":_454,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":_654,
  "header_hex":tuple("%08x"%x for x in _654),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":_696[0][5]//8 if _696 else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
_646=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
_770=b"!<arch>\n";_222=b"!<thin>\n"
def _660(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def _327(data_bytes):
 return data_bytes%2
def ar_core(seq,fmt="primary",_707="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",_528=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if _528:
  chunks=[seq[i:i+_528]for i in range(0,n,_528)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="x/"
 elif _707=="no_slash":
  member_name="identifiers"
 elif _707=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _159=0;_274=0;_600=0;decoded=[];ok=True;_827=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 _654=();_297=();_642=0;_235=0;_591=()
 _275=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def _791(_503):
  nonlocal _591,_275
  hdr,vals,renders=_660("//",len(_503),mtime=mtime,uid=uid,
   gid=gid)
  dpad=_327(len(_503));total_b=60+len(_503)+dpad
  split["extra_member"]+=8*total_b;counts["extra_member"]+=1;_591=vals
  _275=renders
 if fmt=="gnu"or _707=="long":
  _791((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=_660("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;_591=vals
  _275=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
   name_field="#1/11";_554=data_bytes+11;split["extra_member"]+=88
   dpad=_327(_554)
  elif fmt=="gnu"or _707=="long":
   name_field="/0";_554=data_bytes;dpad=_327(data_bytes)
  else:
   name_field=member_name;_554=data_bytes;dpad=_327(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=_660(name_field,_554,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   _654=vals;_297=renders;_642=data_bytes;_235=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;_159+=data_bits
  _274+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  _696.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 total=sum(split.values());_319=0 if fmt=="thin"else _159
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
 ok=bool(ok and decoded==seq);_756=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _756,"chunk_size":_528 or 0,"window":68,"per_chunk":tuple(
  _696),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else _642)+
  _235),"packed_bytes":(0 if fmt=="thin"else _642)+
  _235,"metadata":{"bytes":total_bytes,"pack":_756,
  "unpack":extra_n,"files":_756+extra_n,"name_bytes":len(member_name
  )},"lit_bits":_159,"rep_bits":_274,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":_756+
  extra_n,"extra_n":extra_n,"archive_blocks":_756+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":_642,"check_hex":str(
  _642).ljust(10),"data_bytes":_642,"data_padded_bytes":
  _642+_235,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":_235,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":_654,
  "header_hex":_297,"trailer_vals":_591,"trailer_hex":
  _275,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
_193=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
_157=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def _753(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def _351(value):
 return len(_753(value))
def _631(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def _553(fields):
 size=len(fields);body=_753(size)+fields;crc=_631(body)
 return crc.to_bytes(4,"little")+body,crc,size
def _153(solid=False):
 fields=(_753(1)+_753(0)+_753(1 if solid else 0))
 return _553(fields)
def _192():
 fields=(_753(5)+_753(0)+_753(0))
 return _553(fields)
def _168(name,data_bytes,_816=None):
 if _816 is None:
  _816=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,_816,32,0,2,len(name_b))
 fields=b"".join(_753(x)for x in vals)+name_b;block,crc,size=_553(fields)
 renders=tuple(tuple(_753(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",_351(size)),("type",1),(
  "header_flags",1),("data_size",_351(data_bytes)),("file_flags",
  1),("unpacked_size",_351(_816)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",_351(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def _846(seq,rar4=False,solid=False,extra_block=None,_707=
 "primary",container_mode="primary",data_mode="wlit",_528=None,
 _246=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if _528 or _246:
  size=_528 or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="x"
 elif _707=="long":
  member_name="a"*101
 elif _707=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _159=0;_274=0;_600=0;decoded=[];ok=True;_827=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 _451={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*_451[extra_block];counts["extra_member"]+=1
 first={};volumes=len(chunks)if _246 else 1;_777=7 if rar4 else 8
 _629=13 if rar4 else 8;split["signature"]+=8*_777*volumes
 split["main_header"]+=8*_629*volumes;split["end_header"]+=64*volumes
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  directory=_707=="directory";stored=0 if directory else data_bytes
  _816=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=_168(member_name,stored,
   _816)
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
  _159+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _696.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 total=sum(split.values())
 _319=0 if _707=="directory"else _159
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  _728=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in _728)
  for k in _728:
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
 ok=bool(ok and decoded==seq);_756=len(chunks);total_bytes=total//8
 main_block,main_crc,_585=_153(solid)
 _766,end_crc,_704=_192()
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  _756,"chunk_size":(_528 or 4096)if(_528 or
  _246)else 0,"window":51,"per_chunk":tuple(_696),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":_756,"unpack":extra_n,
  "files":_756+extra_n,"name_bytes":len(member_name)},"lit_bits":
  _159,"rep_bits":_274,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":_756+extra_n,"extra_n"
  :extra_n,"archive_blocks":_756+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  _753(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+_756+extra_n+(2*(volumes-1)if _246 else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,_585,end_crc,_704),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,_704,end_crc),
  "trailer_hex":tuple(tuple(_753(x))for x in(5,0,0)),"magic":
  _157 if rar4 else _193,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
_208=tuple(b"MSCF")
def _829(value):
 return int(value).to_bytes(2,"little")
def _949(value):
 return int(value).to_bytes(4,"little")
def _870(seq,_290=0,reserved_area=False,_790=False,
 set_id=0,_686=0,_707="primary",container_mode="primary",
 data_mode="wlit",_528=None,_431=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528 or _431
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="x"
 elif _707=="long":
  member_name="a"*101
 elif _707=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=_707=="directory";files=len(chunks)
 folders=files if _431 else 1
 _510=12 if reserved_area else 24 if _790 else 0
 extra_n=1 if reserved_area else 2 if _790 else 0
 flags=0x0004 if reserved_area else 0x0003 if _790 else 0
 coff_files=36+_510+8*folders;_413=16+len(member_name)+1
 data_start=coff_files+_413*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_696=[];_583=[];_159=0
 _274=0;_600=0;decoded=[];ok=True;_827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  _159+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _696.append((ei,m,"cab",data_mode,m,8*_413,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 total_blocks=sum(r["blocks"]for r in _583)
 _369=sum(r["stored"]for r in _583)
 total_bytes=data_start+_369+8*total_blocks;folder_starts=[]
 cursor=data_start
 if _431:
  for row in _583:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 _64=[r["blocks"]for r in _583]if _431 else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if _790 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else _159,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":_274}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_319=0 if directory else _159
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
 ok=bool(ok and decoded==seq);first=_583[0]
 _465=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,_686,folder_starts[0],total_blocks,_290,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(_949(total_bytes)),tuple(_949(
  coff_files)),tuple(_949(folder_starts[0])),tuple(_829(
  total_blocks)),tuple(_829(_290)),tuple(_949(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(_696)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(_949(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  _369,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,_465,_465,first["blocks"]),
  "trailer_hex":(tuple(_949(0)),tuple(_829(_465)),tuple(
  _829(_465))),"magic":_208,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":_413,
  "trailer_padded":8,"member_name":member_name,"end_magic":(_290
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  _64),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
_ARJ_ID=(0x60,0xEA)
def _931(value):
 return int(value).to_bytes(2,"little")
def _874(value):
 return int(value).to_bytes(4,"little")
def _825(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def _890(seq,method=0,_744=None,extended=False,_146=0
 ,file_comment=0,_707="primary",container_mode="primary",data_mode=
 "wlit",_528=None):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="x"
 elif _707=="long":
  member_name="a"*101
 elif _707=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 _410="identifiers.arj";directory=_707=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);_572={"volume":0x04,"chapter":0x08}.get(_744,0)
 file_flags=0x01 if _744=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if _146 else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(_410)+1+_146+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_696=[];_583=[];_159=0
 _274=0;_600=0;decoded=[];ok=True;_827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _159+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _696.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _369=sum(r["stored"]for r in _583)
 total_bytes=main_block+files*file_block+_369+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(_410),"main_name_nul":8
  ,"main_comment":8*_146,"main_comment_nul":8,"main_crc":32,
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
  directory else _159,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":_274,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_319=0 if directory else _159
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
 ok=bool(ok and decoded==seq);first=_583[0];archive_blocks=files+2
 _592=(_931(0xEA60)+_931(30)+bytes([30,11,1,2,_572,0,
  2,0])+_874(0)+_874(0)+_874(total_bytes)+_874(0)+
  _931(0)+_931(0)+bytes([0,0]))
 assert len(_592)==34
 main_crc=_825(_592+_410.encode()+b"\x00"+b"c"*
  _146+b"\x00")
 _606=(_931(0xEA60)+_931(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+_874(0)+_874(first["stored"])+
  _874(first["stored"])+_874(_825(first["payload"]))+_931
  (0)+_931(0x20)+_931(0))
 assert len(_606)==34
 file_crc=_825(_606+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,_572,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  _825(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(_592),tuple(_410.encode()),(0,),tuple(
  _874(main_crc)),tuple(_606),tuple(member_name.encode()),(0,),
  tuple(_874(file_crc)),tuple(_931(0xEA60)+_931(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(_696),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(_874(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  _369,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,_572,file_flags),"trailer_hex":(
  tuple(_931(0xEA60)),tuple(_931(0)),tuple(_874(main_crc))),
  "magic":_ARJ_ID,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,_572,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
_423="-lh0-"
def _896(value):
 return int(value).to_bytes(2,"little")
def _840(value):
 return int(value).to_bytes(4,"little")
def _556(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def _301(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def _802(seq,method="-lh0-",level=1,_264=None,_707=
 "primary",container_mode="primary",data_mode="wlit",_528=None):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="x"
 elif _707=="long":
  member_name="a"*101
 elif _707=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=_707=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=_301(_264)
 extra_n=1 if _264 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 _85=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _583=[];_159=0;_274=0;_600=0;decoded=[];ok=True
 _827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _159+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _696.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _369=sum(r["stored"]for r in _583)
 total_bytes=files*header_block+_369+1;has_crc=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*has_crc*files,"os_id":8*has_crc*files,"extended_size":16*has_crc*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else _159,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":_274,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());_319=0 if directory else _159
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
 ok=bool(ok and decoded==seq);first=_583[0];archive_blocks=files+1
 crc16=_556(first["payload"])
 body=(method.encode()+_840(first["stored"])+_840(first["stored"]
  )+_840(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(_896(crc16)+b"U"+_896(len(extended_data)))
 assert len(body)==_85;checksum=sum(body)%256
 _554=(_896(_85)if level==2 else bytes([
  _85]))
 header_bytes=(_554+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(_85,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(_554),(checksum,),tuple(method.encode()),tuple(
  _840(first["stored"])),tuple(member_name.encode()),tuple(_896(
  crc16)),(0x55,)if level else(),tuple(_896(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(_696),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_369,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  _896(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
_419=2;_434=0x1A
def _898(value):
 return int(value).to_bytes(2,"little")
def _911(value):
 return int(value).to_bytes(4,"little")
def _573(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def _813(seq,method=2,_707="primary",container_mode="primary",
 data_mode="wlit",_528=None):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="x"
 elif _707=="long13":
  member_name="a"*13
 elif _707=="truncated":
  member_name=("a"*101)[:13]
 elif _707=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 _598=member_name[:13];nul_pad=13-len(_598)
 directory=_707=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_696=[];_583=[];_159=0
 _274=0;_600=0;decoded=[];ok=True;_827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _159+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _696.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _369=sum(r["stored"]for r in _583)
 total_bytes=files*header_block+_369+2
 split={"marker":8*files,"method":8*files,"filename":8*len(_598)*
  files,"nul_padding":8*nul_pad*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else _159,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":_274,
  "end_marker":16}
 total=sum(split.values());_319=0 if directory else _159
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
 ok=bool(ok and decoded==seq);first=_583[0];archive_blocks=files+1
 crc16=_573(first["payload"]);field=_598.encode()+bytes(nul_pad)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+_911(first["stored"])+
  _898(0x0021)+_898(0)+_898(crc16)+_911(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,_598,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(_598),nul_pad,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(_911(first["stored"
  ])),tuple(_898(0x0021)),tuple(_898(crc16)),tuple(_911(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(_696),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_369,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,nul_pad,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(_898(crc16))),"magic":(
  0x1A,method),"namesize":len(_598),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(_598),nul_pad),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
_484=0;_924=0xFDC4A7DC
def _842(value):
 return int(value).to_bytes(2,"little")
def _873(value):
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
def _596(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def _907(seq,method=0,_707="primary",container_mode="primary",
 data_mode="wlit",_528=None,_146=0,_272=0,
 var_dir=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="x"
 elif _707=="long13":
  member_name="a"*13
 elif _707=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 _598=member_name[:13];nul_pad=13-len(_598);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if _146 else 0)+(1 if _272 else 0)+(1 if
  var_dir else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();_696=[];_583=[];_159=0
 _274=0;_600=0;decoded=[];ok=True;_827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  _159+=data_bits;_274+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  _696.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _369=sum(r["stored"]for r in _583)
 _510=_146+files*(_272+var_dir)
 total_bytes=archive_block_bytes+_146+files*header_block+_510\
  -_146+_369
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(_598)*files,
  "nul_padding":8*nul_pad*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  _510,"data_bits":0 if directory else _159,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":_274}
 total=sum(split.values());_319=0 if directory else _159
 _384=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 _657=tuple(k for k in split if k not in _384 and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in _384)
  for k in _384:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in _657)
  for k in _657:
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
 ok=bool(ok and decoded==seq);first=_583[0];archive_blocks=files+1
 crc16=_634(first["payload"]);field=_598.encode()+bytes(nul_pad)
 assert len(field)==13;first_offset=archive_block_bytes+_146;offsets=[]
 pos=first_offset
 for r in _583:
  offsets.append(pos);pos+=header_block+var_dir+_272+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=_634(first["payload"])
 crc32=_596(first["payload"])
 _61=archive_block_bytes if _146 else 0
 _106=(offsets[0]+header_block+var_dir if _272 else
  0)
 next_offset=offsets[1]if files>1 else 0
 _250=(_873(_924)+_873(first_offset)+_873(0)+
  bytes([2,10])+_873(_61)+_842(_146)+
  bytes(12)+bytes(2))
 assert len(_250)==34
 _425=(_873(_924)+_873(next_offset)+_873(offsets[0
  ])+_842(0x0021)+_842(0)+_842(crc16)+_873(first["stored"
  ])+_873(first["stored"])+bytes([2,10,deleted,0])+_873(
  _106)+_842(_272)+field+bytes([var_dir,0])+
  _873(crc32)+bytes(1))
 assert len(_425)==header_block;header_bytes=_250+_425
 checksum=crc16
 header_vals=(_924,first_offset,0,2,10,_61,
  _146,12,_924,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,_106,
  _272,_598,var_dir,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(_598),nul_pad,13,method)
 header_hex=(tuple(_873(_924)),tuple(_873(first_offset)),
  tuple(_873(0)),(2,),(10,),tuple(_873(_61)),
  tuple(_842(_146)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (_873(_924)),tuple(_873(next_offset)),tuple(_873(
  offsets[0])),tuple(_842(0x0021)),tuple(_842(0)),tuple(_842(
  crc16)),tuple(_873(first["stored"])),tuple(_873(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(_873(_106)),tuple(
  _842(_272)),tuple(field),(var_dir,),(0,),tuple(_873(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(_696),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_369,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,nul_pad,files)
  ,"trailer_hex":((0,),tuple(field),tuple(_842(crc16))),"magic":(
  _924,),"namesize":len(_598),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(_598),nul_pad),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
_653=b"PACK"
def _843(value):
 return int(value).to_bytes(4,"little")
def _875(seq,_707="primary",container_mode="primary",data_mode=
 "wlit",_528=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="x"
 elif _707=="long56":
  member_name="a"*56
 elif _707=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 _598=member_name[:56];nul_pad=56-len(_598);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _583=[];_159=0;_274=0;_600=0;decoded=[];ok=True
 _827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _159+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _696.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _369=sum(r["stored"]for r in _583);_510=0
 total_bytes=archive_block_bytes+_369+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(_598)*files,"nul_padding":8*nul_pad*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  _159,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":_274}
 total=sum(split.values());_319=_159
 _384=("magic","directory_offset","directory_length")
 _657=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in _384)
  for k in _384:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _657)
  for k in _657:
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
 ok=bool(ok and decoded==seq);first=_583[0];archive_blocks=files+1
 field=_598.encode()+bytes(nul_pad);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in _583:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in _583:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 _250=(_653+_843(dir_offset)+_843(dir_length))
 assert len(_250)==12
 _425=(field+_843(offsets[0])+_843(first["stored"]))
 assert len(_425)==header_block;header_bytes=_250+_425
 header_vals=("PACK",dir_offset,dir_length,_598,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _598),nul_pad,56,0,layout,data_mode)
 header_hex=(tuple(_653),tuple(_843(dir_offset)),tuple(_843
  (dir_length)),tuple(field),tuple(_843(offsets[0])),tuple(_843(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(_696),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_369,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  _598),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(_598),nul_pad),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
_648=b"PWAD"
def _925(value):
 return int(value).to_bytes(4,"little")
def _909(seq,_707="primary",_534="primary",container_mode=
 "primary",data_mode="wlit",_528=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="X"
 elif _707=="lower":
  member_name="identifi"
 elif _707=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 _598=member_name[:8];nul_pad=8-len(_598)
 magic=b"IWAD"if _534=="iwad"else _648;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _583=[];_159=0;_274=0;_600=0;decoded=[];ok=True
 _827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _159+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _696.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _369=sum(r["stored"]for r in _583);_510=0
 total_bytes=archive_block_bytes+_369+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(_598)*files,"nul_padding":8*
  nul_pad*files,"extra_entry":0,"data_bits":_159,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  _274}
 total=sum(split.values());_319=_159
 _384=("magic","numlumps","infotableofs")
 _657=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _384)
  for k in _384:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _657)
  for k in _657:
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
 ok=bool(ok and decoded==seq);first=_583[0];archive_blocks=files+1
 field=_598.encode()+bytes(nul_pad);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in _583:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in _583:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 _250=(magic+_925(files)+_925(dir_offset))
 assert len(_250)==12
 _425=(_925(offsets[0])+_925(first["stored"])+field)
 assert len(_425)==header_block;header_bytes=_250+_425
 header_vals=(magic.decode(),files,dir_offset,_598,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _598),nul_pad,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(_925(files)),tuple(_925(
  dir_offset)),tuple(_925(offsets[0])),tuple(_925(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(_696),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_369,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(_598),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _598),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_196=b"KenSilverman"
def _901(value):
 return int(value).to_bytes(4,"little")
def _887(seq,_707="primary",_904="primary",container_mode=
 "primary",data_mode="wlit",_528=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="X.DAT"
 elif _707=="lower":
  member_name="identifi.dat"
 elif _707=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 _598=member_name[:12];nul_pad=12-len(_598)
 signature=b"kensilverman"if _904=="lower_sig"else _196;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _583=[];_159=0;_274=0;_600=0;decoded=[];ok=True
 _827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _159+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _696.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _369=sum(r["stored"]for r in _583);_510=0
 total_bytes=archive_block_bytes+_369+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(_598)*files
  ,"nul_padding":8*nul_pad*files,"size":32*files,"extra_entry":0,
  "data_bits":_159,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":_274}
 total=sum(split.values());_319=_159
 _384=("signature","numfiles");_657=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _384)
  for k in _384:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _657)
  for k in _657:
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
 ok=bool(ok and decoded==seq);first=_583[0];archive_blocks=files+1
 field=_598.encode()+bytes(nul_pad);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in _583:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in _583:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 _250=(signature+_901(files));assert len(_250)==16
 _425=(field+_901(first["stored"]));assert len(_425)==header_block
 header_bytes=_250+_425
 header_vals=(signature.decode(),files,dir_offset,_598,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _598),nul_pad,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(_901(files)),tuple(_901(
  dir_offset)),tuple(field),tuple(_901(first["stored"])),tuple(
  _901(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(_696),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_369,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(_598),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _598),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_237=b"DHF"
def _804(value):
 return int(value).to_bytes(4,"little")
def _805(seq,_707="primary",_904="primary",container_mode=
 "primary",data_mode="wlit",_528=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 size=_528
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if _707=="short":
  member_name="X.DAT"
 elif _707=="lower":
  member_name="identifiers.d"
 elif _707=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 _598=member_name[:13];nul_pad=13-len(_598)
 signature=b"dhf"if _904=="lower_sig"else _237;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();_696=[]
 _583=[];_159=0;_274=0;_600=0;decoded=[];ok=True
 _827=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;_695=(data_bits+7)//8;data_bytes=dict_bytes+_695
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
  _583.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  _159+=data_bits;_274+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  _696.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
   elements.append((len(elements)+1,ei,"literal",_827+t+1,1,(x,index[
    x]),charge,_600))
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
  _827+=m
 _369=sum(r["stored"]for r in _583);_510=0
 total_bytes=archive_block_bytes+_369+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(_598)*files
  ,"nul_padding":8*nul_pad*files,"size":32*files,"extra_entry":0,
  "data_bits":_159,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":_274}
 total=sum(split.values());_319=_159
 _384=("signature","numfiles");_657=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=_319
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in _384)
  for k in _384:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in _657)
  for k in _657:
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
 ok=bool(ok and decoded==seq);first=_583[0];archive_blocks=files+1
 field=_598.encode()+bytes(nul_pad);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in _583:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in _583:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 _250=(signature+_804(files));assert len(_250)==7
 _425=(field+_804(first["stored"]));assert len(_425)==header_block
 header_bytes=_250+_425
 header_vals=(signature.decode(),files,dir_offset,_598,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  _598),nul_pad,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(_804(files)),tuple(_804(
  dir_offset)),tuple(field),tuple(_804(first["stored"])),tuple(
  _804(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  _319,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(_696),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_369,"packed_bytes":_369,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":_159,"rep_bits":
  _274,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":_369,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,nul_pad,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(_598),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  _598),nul_pad),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
_457=b"(This file must be converted with BinHex 4.0)"
_283=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(_283)==64;assert len(_457)==45
def _562(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def _149(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def _326(data):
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
def _530(data,_853):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif _853 and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def _857(seq,_445="primary",line_mode="lf",wrap=64,_707=
 "primary",_721="primary",_271="empty",_946="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if _707=="short":
  member_name="X.DAT"
 elif _707=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 _732="BINA"if _721=="bina_muse"else"TEXT"
 creator="MUSE"if _721=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 _867=payload if _271=="copy"else b"";name_bytes=member_name.encode()
 _626=(bytes([len(name_bytes)])+name_bytes+bytes([0])+_732.
  encode()+creator.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(_867).to_bytes(4,"big"))
 _644=_562(_626);_812=_562(payload)
 _332=_562(_867);header=_626+_644.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+_812.to_bytes(2,"big")+_867+_332.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=_626+payload+_867
 else:
  binary=(header+payload+_812.to_bytes(2,"big")+_867+_332
   .to_bytes(2,"big"))
 _408=len(binary)
 if _946=="run":
  rle,escaped=_326(binary)
 else:
  rle,escaped=_149(binary)
 _768=len(rle);encoded_chars=(8*_768+5)//6
 _900=encoded_chars*6-8*_768
 acc=int.from_bytes(rle,"big")<<_900 if _768 else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(_283[(acc>>shift)&63])
 encoded="".join(chars).encode();assert len(encoded)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[encoded[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 _566=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=_457
 if _445 in("no_banner","banner_excluded"):
  _443=b"";_479=0;_185=0
 elif _445=="banner_no_lf":
  _443=banner;_479=8*len(banner);_185=0
 else:
  _443=banner+eol;_479=8*len(banner);_185=8*len(eol)
 if _445=="colons_lfs_excluded":
  text=banner+encoded
  split={"banner":_479,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(_443+b":"+body+b":"+eol)
  split={"banner":_479,"banner_lf":_185,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*_566,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if _445 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if _445=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif _445=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if _445!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=encoded:
   ok=False
  rev={c:i for i,c in enumerate(_283)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if _900 and value&((1<<_900)-1):
   ok=False
  _944=(value>>_900).to_bytes(_768,"big")if _768 else b""
  if _944!=rle:
   ok=False
  _418=_530(_944,_946=="run")
  if _418!=binary:
   ok=False
  if container_mode=="no_header":
   fork=_418[:data_bytes]if _418 else b""
   rest=_418[data_bytes:]if _418 else b""
   if len(rest)!=4+len(_867):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=_812:
    ok=False
   elif rest[2:2+len(_867)]!=_867:
    ok=False
   elif int.from_bytes(rest[2+len(_867):],"big")!=_332:
    ok=False
  elif container_mode=="no_crcs":
   fork=_418[len(_626):len(_626)+data_bytes]if _418 else b""
   if _418[:len(_626)]!=_626:
    ok=False
  else:
   if _418[:len(header)]!=header:
    ok=False
   fork=_418[len(header):len(header)+data_bytes]if _418 else b""
   tail=_418[len(header)+data_bytes:]if _418 else b""
   if len(tail)!=4+len(_867):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=_812:
    ok=False
   elif tail[2:2+len(_867)]!=_867:
    ok=False
   elif int.from_bytes(tail[2+len(_867):],"big")!=_332:
    ok=False
   if _562(_626)!=_644:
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
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(_457.decode(),member_name,0,_732,creator,0,
  data_bytes,len(_867),_644,_812,_332,_408,
  _768,escaped,encoded_chars,_566,_900,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(_732.encode()),tuple(creator.
  encode()),tuple(_644.to_bytes(2,"big")),tuple(_812.to_bytes(2
  ,"big")),tuple(_332.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(_867)),("encoded_chars",encoded_chars),("lines"
  ,_566))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":_696,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*_768,"packed_bytes":_768,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":_492,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":_408,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":_408,"archive_pad_bytes":_900,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(_644,_812,
  _332,escaped),"trailer_hex":(tuple(_644.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(_457.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  _566,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":encoded}
def _101(data,_751):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if _751=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def _103(chars,_751):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if _751=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def _902(seq,_793="644",_707="primary",line_mode="lf",
 _751="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if _707=="short":
  member_name="X.DAT"
 elif _707=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=_793;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 _447=f"begin {perm} {member_name}";_505=_447.encode()+eol
 _754=b"`"if _751=="backtick"else b" ";zero_line=_754+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 _599=len(chunks);_300=[];_678=0;space_count=0;_610=[]
 for chunk in chunks:
  enc,pad,spaces=_101(chunk,_751);_678+=pad
  space_count+=spaces;_300.append(enc)
  if container_mode=="length_excluded":
   _610.append(enc)
  else:
   _610.append(bytes([32+len(chunk)])+enc)
 encoded=b"".join(_300);encoded_chars=len(encoded)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 _940=container_mode in("no_header_end","header_end_excluded")
 _652=b""if _940 else _505;_637=b""if _940 else end_line
 body=b"".join(line+eol for line in _610)
 text=_652+body+zero_line+_637
 split={"header":0 if _940 else 8*len(_447),"header_lf":0 if
  _940 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*_599,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*_599,"zero_line":8*len(zero_line),
  "end_line":0 if _940 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  _311=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=_754:
    length=raw[0]-32;enc_len=4*((length+2)//3)
    _622=_103(raw[1:1+enc_len],_751)
    if _622 is None or length<1:
     ok=False
     break
    parts.append(_622[:length]);raw=raw[1+enc_len:]
   if raw!=_754:
    ok=False
   _311=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=_754:
    ok=False;_158=lines
   else:
    _158=lines[:-1]
   if len(_158)!=_599:
    ok=False
   parts=[]
   for line in _158:
    if container_mode=="length_excluded":
     _622=_103(line,_751)
     if _622 is None:
      ok=False;_622=b""
     parts.append(_622)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     _622=_103(line[1:],_751)
     if _622 is None:
      ok=False;_622=b""
     parts.append(_622[:length])
   _311=b"".join(parts)
   if container_mode=="length_excluded":
    _311=_311[:data_bytes]
  if _311!=payload:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"uue",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,int(perm),_751,chunk_size,
  data_bytes,_599,len(_505),encoded_chars,_678,byte_pad
  ,len(text),_599,_599,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(_447.encode()),tuple(_754),tuple(b"end"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("chunks",
  _599),("encoded_chars",encoded_chars),("length_chars",_599)
  ,("text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":_696,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_678,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_678,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_678,"archive_pad_bytes":_678,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_599,encoded_chars,_678,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"crc32":0,
  "archive_block_bytes":len(_505)+len(zero_line)+len(end_line),
  "dir_offset":len(_505),"dir_length":_599,"offsets":(len(
  _505),),"header_bytes":_505,"uue_text":text,"uue_data":
  payload,"uue_encoded":encoded}
_380=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def _91(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];_483=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    _483+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(_380[group])
 return bytes(out),pad,_483
def _109(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in _380:
    group=_380.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def _942(seq,_793="644",_707="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if _707=="short":
  member_name="X.DAT"
 elif _707=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=_793;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 _447=f"begin {perm} {member_name}";_505=_447.encode()+eol
 _754=b" "if alphabet_mode=="uue"else b"+";zero_line=_754+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 _599=len(chunks);_300=[];_678=0;zero_count=0;_610=[]
 for chunk in chunks:
  enc,pad,zeros=_91(chunk,alphabet_mode);_678+=pad
  zero_count+=zeros;_300.append(enc)
  if container_mode=="length_excluded":
   _610.append(enc)
  else:
   if alphabet_mode=="uue":
    _498=bytes([32+len(chunk)])
   else:
    _498=_380[len(chunk):len(chunk)+1]
   _610.append(_498+enc)
 encoded=b"".join(_300);encoded_chars=len(encoded)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 _940=container_mode in("no_header_end","header_end_excluded")
 _652=b""if _940 else _505;_637=b""if _940 else end_line
 body=b"".join(line+eol for line in _610)
 text=_652+body+zero_line+_637
 split={"header":0 if _940 else 8*len(_447),"header_lf":0 if
  _940 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*_599,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*_599,"zero_line":8*len(zero_line),
  "end_line":0 if _940 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  _311=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=_754:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in _380:
     length=_380.index(raw[0])
    else:
     length= -1
    enc_len=4*((length+2)//3)
    _622=_109(raw[1:1+enc_len],alphabet_mode)
    if _622 is None or length<1:
     ok=False
     break
    parts.append(_622[:length]);raw=raw[1+enc_len:]
   if raw!=_754:
    ok=False
   _311=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=_754:
    ok=False;_158=lines
   else:
    _158=lines[:-1]
   if len(_158)!=_599:
    ok=False
   parts=[]
   for line in _158:
    if container_mode=="length_excluded":
     _622=_109(line,alphabet_mode)
     if _622 is None:
      ok=False;_622=b""
     parts.append(_622)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in _380:
      length=_380.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     _622=_109(line[1:],alphabet_mode)
     if _622 is None:
      ok=False;_622=b""
     parts.append(_622[:length])
   _311=b"".join(parts)
   if container_mode=="length_excluded":
    _311=_311[:data_bytes]
  if _311!=payload:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"xxe",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,_599,len(_505),encoded_chars,_678,byte_pad
  ,len(text),_599,_599,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(_447.encode()),tuple(_754),tuple(b"end"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("chunks",
  _599),("encoded_chars",encoded_chars),("length_chars",_599)
  ,("text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":_696,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_678,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_678,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_678,"archive_pad_bytes":_678,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_599,encoded_chars,_678,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"crc32":0,
  "archive_block_bytes":len(_505)+len(zero_line)+len(end_line),
  "dir_offset":len(_505),"dir_length":_599,"offsets":(len(
  _505),),"header_bytes":_505,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":encoded,"xxe_alphabet":_380}
def _313(payload,line_size,_437,container_mode):
 _844={0,10,13,61}
 if _437=="tab":
  _844=_844|{9}
 emitted=bytearray();_780=0;escapes=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;_815=len(emitted)%line_size==0
  _529=(_815 and c in(32,46)and _437!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);_780+=1
  elif c in _844 or _529:
   emitted.append(61);emitted.append((c+64)%256);escapes+=1
   if _529 and c not in _844:
    line_start_escapes+=1
  else:
   emitted.append(c);_780+=1
 return(bytes(emitted),_780,escapes,line_start_escapes)
def _50(emitted,container_mode):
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
def _714(seq,line_size=128,_707="primary",line_mode="crlf",
 _437="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=_346(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,_708(v))if v else 0
 if _707=="short":
  member_name="X.DAT"
 elif _707=="lower":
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
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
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
 _486=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  _486+=f" pcrc32={crc32:08x}"
 _505=_447.encode()+eol;_442=_486.encode()+eol
 emitted,_780,escapes,line_start_escapes=_313(payload,
  line_size,_437,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"unescaped_bytes":8*_780,
  "escape_introducers":8*(escapes-line_start_escapes),"escaped_bytes":8*(
  escapes-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*_755,"footer":0 if _940 else 8
  *len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   if f"size={data_bytes}"not in _447:
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   if f"crc32={crc32:08x}"not in _486:
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;_725=len(emitted)
   while _725>0:
    take=min(line_size,_725);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);_725-=take
   if pos!=len(raw):
    ok=False
   _364=b"".join(parts)
  elif not eol:
   _364=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _364=b"".join(rows)
  if _364!=emitted:
   ok=False
  _311=_50(_364,container_mode)
  if _311 is None:
   ok=False;_311=b""
  if _311!=payload:
   ok=False
  if binascii.crc32(_311)&0xFFFFFFFF!=crc32:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"yenc",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,_437,line_size,
  data_bytes,_755,len(_505),len(emitted),escapes,byte_pad,len
  (text),_780,_755,len(emitted),len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"=yend"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("emitted_bytes",len(emitted)),("escape_count",escapes),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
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
  header_hex,"trailer_vals":(_755,len(emitted),escapes,
  line_start_escapes),"trailer_hex":(tuple(_442),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(_505),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(_505),
  "main_block":len(_505),"file_block":len(_505),"crc32":
  crc32,"archive_block_bytes":len(_505)+len(_442),
  "dir_offset":len(_505),"dir_length":_755,"offsets":(len(
  _505),),"header_bytes":_505,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
_880=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
_855=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def _238(payload,alphabet_mode,_317,container_mode):
 alphabet=_855 if alphabet_mode=="urlsafe"else _880;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 _536=len(chars);_531=(-_536)%4
 if _317=="none"or container_mode=="padding_excluded":
  _760=0
 else:
  _760=_531
 encoded=("".join(chars)+"="*_760).encode()
 return encoded,_536,_760
def _20(encoded,alphabet_mode):
 alphabet=_855 if alphabet_mode=="urlsafe"else _880
 try:
  text=encoded.decode("ascii")
 except Exception:
  return None
 _906=text.rstrip("=");_760=len(text)-len(_906)
 if _760>2 or"="in _906:
  return None
 if _760 and len(text)%4:
  return None
 if len(_906)%4==1:
  return None
 if any(c not in alphabet for c in _906):
  return None
 padded=_906+"="*((-len(_906))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def _427(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,_760=_238(payload,alphabet_mode,
  _317,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"encoded_data_chars":8*_536,
  "padding_chars":8*_760,"encoded_line_crlfs":8*len(eol)*_755,
  "footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_20(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"base64",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,len(encoded),len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("padding_count",_760),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"base64_text":text,"base64_data":payload,"base64_encoded":
  encoded}
_861=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
_845=("0123456789ABCDEFGHIJKLMNOPQRSTUV");_773={0:0,1:2,2:4,3:5,4:7,5:8}
_826={0:0,2:6,4:4,5:3,7:1}
def _210(payload,alphabet_mode,_317,container_mode):
 alphabet=_845 if alphabet_mode=="hex"else _861;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=_773[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 _536=len(chars);_531=(-_536)%8
 if _317=="none"or container_mode=="padding_excluded":
  _760=0
 else:
  _760=_531
 encoded=("".join(chars)+"="*_760).encode()
 return encoded,_536,_760
def _29(encoded,alphabet_mode):
 alphabet=_845 if alphabet_mode=="hex"else _861
 try:
  text=encoded.decode("ascii").upper()
 except Exception:
  return None
 _906=text.rstrip("=");_760=len(text)-len(_906)
 if"="in _906:
  return None
 rem=len(_906)%8
 if rem not in _826:
  return None
 if _760 and(len(text)%8 or _760!=_826[rem]):
  return None
 if any(c not in alphabet for c in _906):
  return None
 padded=_906+"="*((-len(_906))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def _493(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,_760=_210(payload,alphabet_mode,
  _317,container_mode)
 if label_mode=="lower_encoded":
  encoded=encoded.lower()
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"encoded_data_chars":8*_536,
  "padding_chars":8*_760,"encoded_line_crlfs":8*len(eol)*_755,
  "footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_29(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"base32",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,len(encoded),len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("padding_count",_760),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"base32_text":text,"base32_data":payload,"base32_encoded":
  encoded}
_B16="0123456789ABCDEF";_525="0123456789abcdef"
def _212(payload,alphabet_mode,_317,container_mode):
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
def _19(encoded,alphabet_mode):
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
 alphabet=_525 if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def _471(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,_760=_212(payload,alphabet_mode,
  _317,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"encoded_data_chars":8*_536,
  "padding_chars":8*_760,"encoded_line_crlfs":8*len(eol)*_755,
  "footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_19(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"base16",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,len(encoded),len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("padding_count",_760),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"base16_text":text,"base16_data":payload,"base16_encoded":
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
def _195(payload,alphabet_mode,_317,container_mode):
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
def _516(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  _447="<~";_486="~>"
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,_760=_195(payload,alphabet_mode,
  _317,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"encoded_data_chars":8*_536,
  "padding_chars":8*_760,"encoded_line_crlfs":8*len(eol)*_755,
  "footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_24(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"base85",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,len(encoded),len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("padding_count",_760),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"base85_text":text,"base85_data":payload,"base85_encoded":
  encoded}
_919=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
_477=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
_435=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def _114(alphabet_mode):
 if alphabet_mode=="flickr":
  return _477
 if alphabet_mode=="ripple":
  return _435
 return _919
def _209(payload,alphabet_mode,_317,container_mode):
 alpha=_114(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 _502="".join(reversed(digits));encoded=alpha[0]*zeros+_502
 if alphabet_mode=="space":
  groups=[encoded[i:i+8]for i in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw)-zeros,zeros
def _21(encoded,alphabet_mode):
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
 alpha=_114(alphabet_mode)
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
def _512(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,_760=_209(payload,alphabet_mode,
  _317,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"encoded_data_chars":8*_536,
  "padding_chars":8*_760,"encoded_line_crlfs":8*len(eol)*_755,
  "footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_21(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"base58",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,len(encoded),len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("padding_count",_760),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"base58_text":text,"base58_data":payload,"base58_encoded":
  encoded}
_321=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
_559=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
_635=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def _112(alphabet_mode):
 if alphabet_mode=="upper":
  return _559
 if alphabet_mode=="lower":
  return _635
 return _321
def _219(payload,alphabet_mode,_317,container_mode):
 alpha=_112(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 _502="".join(reversed(digits));encoded=alpha[0]*zeros+_502
 if alphabet_mode=="space":
  groups=[encoded[i:i+8]for i in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw)-zeros,zeros
def _27(encoded,alphabet_mode):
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
 alpha=_112(alphabet_mode)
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
def _464(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,_760=_219(payload,alphabet_mode,
  _317,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"encoded_data_chars":8*_536,
  "padding_chars":8*_760,"encoded_line_crlfs":8*len(eol)*_755,
  "footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_27(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"base62",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,len(encoded),len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("padding_count",_760),(
  "text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"base62_text":text,"base62_data":payload,"base62_encoded":
  encoded}
_659=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def _201(payload,alphabet_mode,_317,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(_659[d]for d in digits);i+=2
 _570=len(chars);_406=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(_659[d]for d in digits);_406=2
 encoded="".join(chars)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
  if groups:
   _570+=len(groups)-1
 raw=encoded.encode()
 return raw,_570,_406
def _18(encoded,alphabet_mode):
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
 if any(c not in _659 for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[_659.index(c)for c in text];raw=bytearray()
 _819=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,_819,3):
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
def _430(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,_760=_201(payload,alphabet_mode,
  _317,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"full_pair_chars":8*_536,
  "final_single_byte_chars":8*_760,"encoded_line_crlfs":8*len(eol)*
  _755,"footer":0 if _940 else 8*len(_486),"footer_crlf":
  0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_18(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"base45",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,encoded.count(b" "),len(_442),len
  (_442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("final_single_byte_chars",
  _760),("space_chars",encoded.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"base45_text":text,"space_chars":encoded.count(b" "),
  "base45_data":payload,"base45_encoded":encoded}
_541=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def _513(payload,alphabet_mode,_317,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 _760=(-len(data))%4;padded=data+bytes(_760);chars=[]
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
  chars.extend(_541[d]for d in digits)
 encoded="".join(chars)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw),_760
def _59(encoded,alphabet_mode):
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
 if any(c not in _541 for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[_541.index(c)for c in text];raw=bytearray()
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
def _888(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,_760=_513(payload,alphabet_mode,
  _317,container_mode)
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"encoded_chars":8*_536,
  "encoded_line_crlfs":8*len(eol)*_755,"footer":0 if _940 else 8
  *len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_59(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)<_565:
   ok=False
  if any(_311[_565:]):
   ok=False
  _311=_311[:_565]
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"z85",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,encoded.count(b" "),len(_442),len
  (_442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("zero_pad_bytes",_760),
  ("space_chars",encoded.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"z85_text":text,"space_chars":encoded.count(b" "),
  "z85_data":payload,"z85_encoded":encoded}
_291=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def _292(mode):
 if mode=="rev_alpha":
  return _291[::-1]
 return _291
def _79(data,mode):
 alpha=_292(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def _231(payload,alphabet_mode,_317,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 encoded,stats=_79(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[encoded[j:j+8]for j in range(0,len(encoded),8)];encoded=" ".join(groups)
 raw=encoded.encode()
 return raw,len(raw),stats
def _16(encoded,alphabet_mode):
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
 alpha=_292(alphabet_mode)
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
 back=bytes(raw);again,_stats=_79(back,alphabet_mode)
 if again!=text:
  return None
 return back
def _509(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats=_231(payload,alphabet_mode,
  _317,container_mode)
 (chunk13,chunk14,pair_count,final_n,final_b,_760)=stats
 if line_size:
  lines=[encoded[i:i+line_size]for i in range(0,len(encoded),line_size)]
 else:
  lines=[encoded]if encoded else[]
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=b"".join(line+eol for line in lines)
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"encoded_chars":8*_536,
  "encoded_line_crlfs":8*len(eol)*_755,"footer":0 if _940 else 8
  *len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  if not eol:
   _340=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=_755:
    ok=False
   _340=b"".join(rows)
  if _340!=encoded:
   ok=False
  _311=_16(_340,alphabet_mode)
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"base91",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),len(encoded),_760,byte_pad,
  len(text),_536,_755,encoded.count(b" "),len(_442),len
  (_442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",len(encoded)),("final_flush_chars",
  _760),("space_chars",encoded.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",chunk13),("chunk14_count",chunk14),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,len(encoded),_760,_536)
  ,"trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"base91_text":text,"space_chars":encoded.count(b" "),
  "base91_data":payload,"base91_encoded":encoded}
def _450(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=_450(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def _730(data,i,cur,limit,mode):
 b=data[i];ln=_450(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def _220(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=_730(data,i,len(cur),limit,mode)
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
def _539(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _220(data,alphabet_mode,line_size,eol)
def _156(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(_699):
   return None
  _937=[]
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
   _937.append(content)
 else:
  _937=[];pos=0
  for j,ln in enumerate(_699):
   content=body[pos:pos+ln]
   if len(content)!=ln:
    return None
   pos+=ln
   if j<len(_699)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if content[-1:]in(b" ",b"\t"):
    return None
   _937.append(content)
  if pos!=len(body):
   return None
 if[len(c)for c in _937]!=_699:
  return None
 text=b"".join(_937)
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
 back=bytes(out);again,_c,_s,_l=_220(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qp_core(seq,line_size=76,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_539(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"literal_chars":8*_783,"escaped_triplets"
  :24*_684,"literal_space_tab":8*_469,"escaped_space_tab":24*
  _506,"soft_breaks":8*_760,"soft_break_crlfs":8*len(eol)*
  _760,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _940
  else 8*len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_156(_340,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"qp",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("soft_breaks",_760),(
  "literal_space_tab",_469),("text_bytes",len(text)),(
  "literal_count",_783),("escaped_count",_684),(
  "escaped_space_tab",_506),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"qp_text":text,"space_chars":_469,"qp_data":payload,
  "qp_encoded":encoded}
_627=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
_941=set(b"!$&'()*+,;=")
def _331(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in _627:
  return True
 if mode=="subdelims"and byte in _941:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def _612(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if _331(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def _182(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=_612(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 _760=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],_760,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def _489(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _182(data,alphabet_mode,line_size,eol)
def _124(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(_699):
   return None
  _937=rows
 else:
  _937=[];pos=0
  for ln in _699:
   content=body[pos:pos+ln]
   if len(content)!=ln:
    return None
   pos+=ln;_937.append(content)
  if pos!=len(body):
   return None
 if[len(c)for c in _937]!=_699:
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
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
  elif _331(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=_182(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _823(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_489(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"literal_chars":8*_783,"percent_triplets"
  :24*_684,"line_crlfs":8*len(eol)*_760,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if _940 else 8*len(_486),
  "footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_124(_340,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1)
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"pct",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "space_count",_469),("text_bytes",len(text)),("literal_count",
  _783),("escaped_count",_684),("plus_count",_506),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"pct_text":text,"space_chars":_469,"pct_data":
  payload,"pct_encoded":encoded}
def _414(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def _320(data,mode):
 offset=_414(mode)
 return"".join(chr(offset+byte)for byte in data)
def _216(data,mode):
 mapped=_320(data,mode)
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
def _129(data,mode,line_size,eol):
 raw=_216(data,mode);mapped=_320(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);_895=len(mapped)-basic
 hyphens=raw.count(b"-");_373=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,_895,hyphens,_373,_760,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def _316(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _129(data,alphabet_mode,line_size,eol)
def _98(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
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
 back=bytes(out);again,_c,_s,_l=_129(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _784(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_316(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"punycode_body_chars":8*(_536-
  _469),"delimiter_hyphens":8*_469,"line_crlfs":8*len(eol)*
  _760,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _940
  else 8*len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_98(_340,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"puny",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "delimiter_hyphens",_469),("text_bytes",len(text)),(
  "basic_count",_783),("nonbasic_count",_684),(
  "first_hyphen_pos",_506),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"puny_text":text,"hyphen_chars":_469,"puny_data":
  payload,"puny_encoded":encoded}
def _353(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def _393(data,mode):
 offset=_353(mode)
 return"".join(chr(offset+byte)for byte in data)
_UTF7_D=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def _322(ch,mode):
 if mode=="optional":
  return ch in _UTF7_D
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def _412(mapped):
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
def _194(data,mode):
 mapped=_393(data,mode)
 if mode=="optional":
  return _412(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def _560(raw,mode):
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
def _113(data,mode,line_size,eol):
 raw=_194(data,mode);mapped=_393(data,mode)
 direct=sum(1 for ch in mapped if _322(ch,mode));shifted=len(mapped)-direct
 starts,terms=_560(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,shifted,len(starts),starts[0]if starts else-1,_760,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def _399(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _113(data,alphabet_mode,line_size,eol)
def _88(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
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
 offset=_353(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=_113(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _741(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_399(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"utf7_body_chars":8*(_536-_469-
  _647),"shift_starts":8*_469,"shift_terminators":8*
  _647,"line_crlfs":8*len(eol)*_760,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _940 else 8*len(_486),
  "footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_88(_340,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"utf7",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "shift_starts",_469),("text_bytes",len(text)),("direct_count",
  _783),("shifted_count",_684),("first_shift_pos",_506),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",_647),("shift_start_positions",_689),(
  "shift_terminator_positions",_950))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"utf7_text":text,"shift_chars":_469,"utf7_data":
  payload,"utf7_encoded":encoded}
def _372(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def _368(byte,mode):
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
def _191(data,mode):
 return"".join(_368(byte,mode)for byte in data).encode("ascii")
def _655(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;_683=0;i=0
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
    _683+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 _799=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-_799-u_count-_683
 return(_799,u_count,esc,first,_683,tuple(dist),other)
def _111(data,mode,line_size,eol):
 raw=_191(data,mode)
 (_799,u_count,esc,first,_683,dist,other)=_655(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_799,u_count,esc,first,_760,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_683,
  dist,other)
 return body,encoded_chars,stats,lines
def _383(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _111(data,alphabet_mode,line_size,eol)
def _99(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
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
 back=bytes(out);again,_c,_s,_l=_111(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _758(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_383(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"backslash_chars":8*_783,"u_chars":8*
  _684,"hex_digit_chars":8*_647,"other_body_chars":8*_950,
  "line_crlfs":8*len(eol)*_760,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_99(_340,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"uesc",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("backslash_count"
  ,_783),("u_count",_684),("first_escape_pos",_506),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_647),("hex_digit_distribution",_689),(
  "other_body_chars",_950))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"uesc_text":text,"escape_chars":_469,"uesc_data":
  payload,"uesc_encoded":encoded}
def _385(byte,mode):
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
def _243(data,mode):
 return"".join(_385(byte,mode)for byte in data).encode("ascii")
def _253(mode):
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
def _582(raw,mode):
 dist=[0]*16;ent=0;first= -1;_683=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=_253(mode);i=0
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
     _683+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-_683-semi
 return(amp,hash_count,ent,first,_683,tuple(dist),other,x_count,semi
  )
def _118(data,mode,line_size,eol):
 raw=_243(data,mode)
 (amp,hash_count,ent,first,_683,dist,other,x_count,semi)=_582(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,_760,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_683,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def _336(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _118(data,alphabet_mode,line_size,eol)
def _97(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_253(mode)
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
 back=bytes(out);again,_c,_s,_l=_118(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _715(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_336(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,x_count,
  _538)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"ampersand_chars":8*_783,"hash_chars":8*
  _684,"x_chars":8*x_count,"hex_digit_chars":8*_647,
  "semicolon_chars":8*_538,"other_body_chars":8*_950,
  "line_crlfs":8*len(eol)*_760,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_97(_340,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"hent",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "entity_count",_469),("text_bytes",len(text)),("ampersand_count"
  ,_783),("hash_count",_684),("first_entity_pos",_506),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_647),("hex_digit_distribution",_689),(
  "other_body_chars",_950),("x_count",x_count),("semicolon_count",
  _538),("body_chars",_536))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"hent_text":text,"entity_chars":_469,"hent_data":
  payload,"hent_encoded":encoded}
def _462(byte,mode):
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
def _276(data,mode):
 return"".join(_462(byte,mode)for byte in data).encode("ascii")
def _362(mode):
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
def _705(raw,mode):
 dist=[0]*16;ent=0;first= -1;_683=0;_799=0;leading=0;space=0
 pat=_362(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_799+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));leading+=lead
   for c in digits:
    _683+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_799-_683-space
 return(_799,leading,ent,first,_683,tuple(dist),other,space,
  _683-leading)
def _163(data,mode,line_size,eol):
 raw=_276(data,mode)
 (_799,leading,ent,first,_683,dist,other,space,_905)=_705(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_799,leading,ent,first,_760,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_683,
  dist,other,space,_905)
 return body,encoded_chars,stats,lines
def _417(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _163(data,alphabet_mode,line_size,eol)
def _117(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_362(mode)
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
 back=bytes(out);again,_c,_s,_l=_163(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _831(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_417(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,x_count,
  _538)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"backslash_chars":8*_783,
  "leading_zero_hex_digit_chars":8*_684,"other_hex_digit_chars":8*
  _538,"space_chars":8*x_count,"other_body_chars":8*_950,
  "line_crlfs":8*len(eol)*_760,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_117(_340,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"css",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("backslash_count"
  ,_783),("leading_zero_hex_digit_count",_684),(
  "first_escape_pos",_506),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_647),(
  "hex_digit_distribution",_689),("other_body_chars",_950),(
  "space_count",x_count),("other_hex_digit_count",_538),(
  "body_chars",_536))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"css_text":text,"escape_chars":_469,"css_data":
  payload,"css_encoded":encoded}
def _597(byte,mode):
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
def _409(data,mode):
 return"".join(_597(byte,mode)for byte in data).encode("ascii")
def _426(mode):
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
def _894(raw,mode):
 dist=[0]*16;ent=0;first= -1;_683=0;_799=0;u_count=0;brace=0;_672=0
 pat=_426(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_799+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    _672+=1
   for c in digits:
    _683+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_799-u_count-brace-_683
 return(_799,u_count,ent,first,_683,tuple(dist),other,brace,
  _672)
def _190(data,mode,line_size,eol):
 raw=_409(data,mode)
 (_799,u_count,ent,first,_683,dist,other,brace,_672)=_894(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_799,u_count,ent,first,_760,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_683,
  dist,other,brace,_672)
 return body,encoded_chars,stats,lines
def _535(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _190(data,alphabet_mode,line_size,eol)
def _174(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_426(mode)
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
 back=bytes(out);again,_c,_s,_l=_190(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def js_core(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_535(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,x_count,
  _538)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"backslash_chars":8*_783,"u_chars":8*
  _684,"brace_chars":8*x_count,"hex_digit_chars":8*_647,
  "other_body_chars":8*_950,"line_crlfs":8*len(eol)*_760,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _940 else 8*
  len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_174(_340,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"js",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("backslash_count"
  ,_783),("u_count",_684),("first_escape_pos",_506),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_647),("hex_digit_distribution",_689),(
  "other_body_chars",_950),("brace_count",x_count),(
  "first_hex_digit_one_count",_538),("body_chars",_536))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"js_text":text,"escape_chars":_469,"js_data":payload
  ,"js_encoded":encoded}
def _267(byte,mode):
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
def _148(data,mode):
 return"".join(_267(byte,mode)for byte in data).encode("ascii")
def _227(mode):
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
def _458(raw,mode):
 dist=[0]*16;ent=0;first= -1;_683=0;_799=0;x_count=0;brace=0;_672=0
 pat=_227(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);_799+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    _672+=1
   for c in digits:
    _683+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-_799-x_count-brace-_683
 return(_799,x_count,ent,first,_683,tuple(dist),other,brace,
  _672)
def _105(data,mode,line_size,eol):
 raw=_148(data,mode)
 (_799,x_count,ent,first,_683,dist,other,brace,_672)=_458(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(_799,x_count,ent,first,_760,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_683,
  dist,other,brace,_672)
 return body,encoded_chars,stats,lines
def _257(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _105(data,alphabet_mode,line_size,eol)
def _71(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_227(mode)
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
 back=bytes(out);again,_c,_s,_l=_105(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _649(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_257(payload,alphabet_mode,
  line_size,eol)
 (_783,_684,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,x_count,
  _538)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"backslash_chars":8*_783,"x_chars":8*
  _684,"brace_chars":8*x_count,"hex_digit_chars":8*_647,
  "other_body_chars":8*_950,"line_crlfs":8*len(eol)*_760,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _940 else 8*
  len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_71(_340,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"regex",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("backslash_count"
  ,_783),("x_count",_684),("first_escape_pos",_506),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",_647),("hex_digit_distribution",_689),(
  "other_body_chars",_950),("brace_count",x_count),(
  "first_hex_digit_one_count",_538),("body_chars",_536))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"regex_text":text,"escape_chars":_469,"regex_data":
  payload,"regex_encoded":encoded}
_197={}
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
def _341(packed_bytes,n,coder="lzma2",_707="identifiers",bcj
 =False,_497=False,files=1,folders=None,_279=None,
 _335=None):
 if folders is None:
  folders=1;_279=[packed_bytes];_335=[n]
 pack=(1+_7z_u64(0)+_7z_u64(folders)+1+sum(_7z_u64(x)for x in
  _279)+1+1+4*folders+1)
 if coder=="lzma1":
  _391=1+3+_7z_u64(5)+5
 elif coder=="copy":
  _391=1+1
 else:
  _391=1+1+_7z_u64(1)+1
 if bcj:
  _391+=1+4
 unpack=(1+1+_7z_u64(folders)+1+folders*(_7z_u64(2 if bcj else 1)+
  _391)+1+sum(_7z_u64(x)for x in _335)+(_7z_u64(n)if bcj
  else 0)+1+1+4*folders+1)
 if _707=="none":
  name_prop=0;name_bytes=0
 elif _707=="x":
  name_bytes=4;name_prop=1+_7z_u64(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+_7z_u64(1+24*files)+1+24*files
 _628=(1+_7z_u64(files)+name_prop+(32 if _497 else 0)+1)
 total=1+1+pack+unpack+1+_628+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":_628,
  "name_bytes":name_bytes,"name_prop":name_prop}
def _482(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,_424=False,_847=4,coder="lzma2",
 container_mode="primary",_707="identifiers",solid=None,bcj=False,
 _497=False):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 wlit=max(1,_708(v))if v else 0
 _719=chunk_size if coder=="lzma2"else max(1,n)
 _576=[seq[i:i+_719]for i in range(0,n,_719)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;_135=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;_176=0;_333=0
 packed_bits=0;_600=0;decoded=[];ok=True;_279=[]
 for ci,chunk in enumerate(_576):
  base=ci*_719;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;_492=0;counts["uncompressed_chunk"]+=1
   _600+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    _600))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;_333+=pad;packed_bits+=payload+pad
   _279.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,_492,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=_593(chunk,i,window,max_len,overlap,_424)
   _367=ell<min_match
   if lazy and not _367 and i+1<m:
    _876,_dn=_593(chunk,i+1,window,max_len,overlap,_424)
    if _876>=ell+1:
     _367=True
   if _367:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if _847>0 else[];tokens=[];_625=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    _899=_708(ell)
    if _847>0 and arg in ring:
     slot=ring.index(arg);charge=4+_899;tkind="rep_match"
    else:
     slot= -1;charge=20+_899;tkind="explicit_match"
    if _847>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[_847:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   _625+=charge
  if coder=="lzma1":
   choice="lzma";_492=0;payload=_625+32;pad=(-payload)%8;savings=0
   reset="lzma1"
  else:
   _390=_625+32;_803=(-_390)%8;_223=m*wlit
   _611=(-_223)%8
   if 48+_390+_803<=24+_223+_611:
    choice="lzma"
   else:
    choice="uncompressed"
   savings=(24+_223+_611-(48+_390+_803))
   if choice=="lzma":
    _492=48;payload=_390;pad=_803;reset="dict+state+props"
   else:
    _492=24;payload=_223;pad=_611;reset="uncompressed"
    savings= -savings
  chunk_headers+=_492;_333+=pad;packed_bits+=_492+payload+pad
  _279.append((_492+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   _492,payload,pad,savings))
  if choice=="lzma":
   _135+=_625;_176+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    _600+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,_600))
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
   uncomp_bits+=payload;_600+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    _600))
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
 if solid=="nonsolid"and len(_576)>1:
  end_control=8*len(_576)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=_341(packed_bytes,n,coder=coder,_707=_707,bcj=
   bcj,_497=_497,files=files,folders=len(_576)or 1,
   _279=_279 or[0],_335=[len(c)for c in
   _576]or[0])
 else:
  meta=_341(packed_bytes,n,coder=coder,_707=_707,bcj=
   bcj,_497=_497,files=files)
 signature=256;_281=8*meta["bytes"]
 if container_mode=="encoded_header":
  h_bytes=meta["bytes"];_302=24+8*h_bytes+8
  enc=_341(_302//8,h_bytes);_737=1+enc["pack"]+enc["unpack"]+1
  _281=8*_737+_302
  meta=dict(meta,bytes=_737,encoded_header_packed=_302)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  _281=0
 elif container_mode=="no_container":
  signature=0;_281=0
 _263=_135+uncomp_bits
 split={"signature":signature,"metadata":_281,"chunk_headers":
  chunk_headers,"tokens":_263,"end_marker":_176,
  "padding":_333,"end_control":end_control}
 total=sum(split.values());payload=_263+_176;header=total-payload
 fixed=total-_263
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(_576),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
_197={}
def _254(byte,mode):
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
def _139(data,mode):
 return"".join(_254(byte,mode)for byte in data).encode("ascii")
def _186(mode):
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
def _453(raw,mode):
 dist=[0]*16;ent=0;first= -1;_683=0;dollar=0;quote=0;_799=0;u_count=0
 zero=0;one=0;pat=_186(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_799+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    _683+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_799-u_count-zero-one-_683
 return(dollar,quote,_799,u_count,zero,one,ent,first,_683,tuple
  (dist),other)
def _94(data,mode,line_size,eol):
 raw=_139(data,mode)
 (dollar,quote,_799,u_count,zero,one,ent,first,_683,dist,other)\
  =_453(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_799,u_count,zero,one,ent,first,_760,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,_683,dist,other)
 return body,encoded_chars,stats,lines
def _299(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _94(data,alphabet_mode,line_size,eol)
def _69(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_186(mode)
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
 back=bytes(out);again,_c,_s,_l=_94(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _641(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_299(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_783,u_count,zero_count,one_count,
  _469,_506,_760,_555,max_line_len,mean_line_len
  ,_647,_689,_950)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_783,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  _647,"other_body_chars":8*_950,"line_crlfs":8*len(eol)*
  _760,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _940
  else 8*len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_69(_340,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"shell",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_783)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",_506),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_647),(
  "hex_digit_distribution",_689),("other_body_chars",_950),(
  "body_chars",_536))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"shell_text":text,"escape_chars":_469,"shell_data":
  payload,"shell_encoded":encoded}
_371=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def _286(byte,mode):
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
def _179(data,mode):
 return"".join(_286(byte,mode)for byte in data).encode("ascii")
def _236(mode):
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
def _416(raw,mode):
 _574=mode in _371;dist=[0]*(8 if _574 else 16);ent=0;first= -1
 dollar=0;quote=0;_799=0;u_count=0;x_count=0;_446=0;_683=0
 pat=_236(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_799+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if _574:
    _446+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _683+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_799-u_count-x_count-_446-_683
 return(dollar,quote,_799,u_count,x_count,_446,ent,first,
  _683,tuple(dist),other)
def _92(data,mode,line_size,eol):
 raw=_179(data,mode)
 (dollar,quote,_799,u_count,x_count,_446,ent,first,_683,
  dist,other)=_416(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_286(byte,mode).encode("ascii")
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
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_799,u_count,x_count,_446,ent,first,
  _760,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,_683,dist,other)
 return body,encoded_chars,stats,lines
def _258(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _92(data,alphabet_mode,line_size,eol)
def _82(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_236(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in _371:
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
 back=bytes(out);again,_c,_s,_l=_92(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _589(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_258(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_783,u_count,x_count,octal_digit_count,
  _469,_506,_760,_555,max_line_len,mean_line_len
  ,_647,_689,_950)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_783,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  _647,"other_body_chars":8*_950,"line_crlfs":8*len(eol)*
  _760,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _940
  else 8*len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_82(_340,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"octal",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_783)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_506),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _647),("digit_distribution",_689),("other_body_chars",
  _950),("body_chars",_536))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"octal_text":text,"escape_chars":_469,"octal_data":
  payload,"octal_encoded":encoded}
_121=("octalesc",)
def _487(byte,mode):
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
def _260(data,mode):
 return"".join(_487(byte,mode)for byte in data).encode("ascii")
def _343(mode):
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
def _789(raw,mode):
 _574=mode in _121;dist=[0]*(8 if _574 else 16);ent=0
 first= -1;dollar=0;quote=0;_799=0;u_count=0;x_count=0;_446=0;_683=0
 pat=_343(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);_799+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if _574:
    _446+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _683+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-_799-u_count-x_count-_446-_683
 return(dollar,quote,_799,u_count,x_count,_446,ent,first,
  _683,tuple(dist),other)
def _138(data,mode,line_size,eol):
 raw=_260(data,mode)
 (dollar,quote,_799,u_count,x_count,_446,ent,first,_683,
  dist,other)=_789(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_487(byte,mode).encode("ascii")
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
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,_799,u_count,x_count,_446,ent,first,
  _760,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,_683,dist,other)
 return body,encoded_chars,stats,lines
def _521(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _138(data,alphabet_mode,line_size,eol)
def _116(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_343(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in _121:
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
 back=bytes(out);again,_c,_s,_l=_138(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _936(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_521(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,_783,u_count,x_count,octal_digit_count,
  _469,_506,_760,_555,max_line_len,mean_line_len
  ,_647,_689,_950)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*_783,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  _647,"other_body_chars":8*_950,"line_crlfs":8*len(eol)*
  _760,"final_crlf":8*len(eol)if lines else 0,"footer":0 if _940
  else 8*len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_116(_340,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"hex",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",_783)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_506),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _647),("digit_distribution",_689),("other_body_chars",
  _950),("body_chars",_536))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"hex_text":text,"escape_chars":_469,"hex_data":
  payload,"hex_encoded":encoded}
_284=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
_56=("octalesc",)
def _187(byte,mode):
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
def _134(data,mode):
 return"".join(_187(byte,mode)for byte in data).encode("ascii")
def _177(mode):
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
def _203(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def _394(raw,mode):
 _420=mode in _284;_574=mode in _56
 if _420:
  dist=[0]*2
 elif _574:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;_799=0;zero_count=0;x_count=0
 _446=0;_683=0;_363=0;pat=_177(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_203(m,mode);b_count+=token.count(98)
   _799+=token.count(92);x_count+=token.count(120)
   if _420:
    _363+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _574:
    _446+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _683+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-_799-zero_count-x_count-_446\
  -_683
 return(b_count,one_count,_799,zero_count,x_count,_446,ent,
  first,_683,tuple(dist),other,_363)
def _78(data,mode,line_size,eol):
 raw=_134(data,mode)
 (b_count,one_count,_799,zero_count,x_count,_446,ent,first,
  _683,dist,other,_363)=_394(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_187(byte,mode).encode("ascii")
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
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,_799,zero_count,x_count,_446,ent,
  first,_760,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,_683,dist,other,_363)
 return body,encoded_chars,stats,lines
def _225(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _78(data,alphabet_mode,line_size,eol)
def _66(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_177(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_203(m,mode)
   if mode in _284:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _56:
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
 back=bytes(out);again,_c,_s,_l=_78(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _472(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_225(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,_783,zero_count,x_count,octal_digit_count,
  _469,_506,_760,_555,max_line_len,mean_line_len
  ,_647,_689,_950,binary_digit_count)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*_783,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*_647,"other_body_chars":8*_950,
  "line_crlfs":8*len(eol)*_760,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if _940 else 8*len(_486),"footer_crlf":0 if
  _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_66(_340,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"binary",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",_783),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",_506),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",_647),(
  "digit_distribution",_689),("other_body_chars",_950),(
  "body_chars",_536),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"binary_text":text,"escape_chars":_469,"binary_data"
  :payload,"binary_encoded":encoded}
_241=("primary","boundary","check","minimal","chrprint")
_45=("primary","boundary","check","minimal","chrprint",
 "dent")
_38=("binesc",);_40=("octalesc",)
def _151(byte,mode):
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
def _96(data,mode):
 return"".join(_151(byte,mode)for byte in data).encode("ascii"
  )
def _115(mode):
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
def _175(m,mode):
 return m.group(1)
def _294(raw,mode):
 _395=mode in _45;_420=mode in _38
 _574=mode in _40
 if _395:
  dist=[0]*10
 elif _420:
  dist=[0]*2
 elif _574:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;_799=0;binary_digit_count=0
 x_count=0;_446=0;_683=0;pat=_115(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_175(m,mode);d_count+=token.count(100)
   _799+=token.count(92);x_count+=token.count(120)
   if _395:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _420:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif _574:
    _446+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _683+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-_799-binary_digit_count-x_count\
  -_446-_683
 total_digit_count=decimal_digit_count+binary_digit_count+_446+_683
 return(d_count,decimal_digit_count,_799,binary_digit_count,x_count,
  _446,ent,first,_683,tuple(dist),other,total_digit_count)
def _55(data,mode,line_size,eol):
 raw=_96(data,mode)
 (d_count,decimal_digit_count,_799,binary_digit_count,x_count,
  _446,ent,first,_683,dist,other,total_digit_count)=_294(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_151(byte,mode).encode("ascii")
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
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,_799,binary_digit_count,x_count,
  _446,ent,first,_760,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,_683,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def _165(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _55(data,alphabet_mode,line_size,eol)
def _48(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_115(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_175(m,mode)
   if mode in _241:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _38:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _40:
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
 back=bytes(out);again,_c,_s,_l=_55(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _344(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_165(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,_783,binary_digit_count,x_count,
  octal_digit_count,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,
  total_digit_count)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*_783,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*_647,"other_body_chars":8*
  _950,"line_crlfs":8*len(eol)*_760,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _940 else 8*len(_486),
  "footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_48(_340,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"decimal",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  _783),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _506),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_647),("digit_distribution",
  _689),("other_body_chars",_950),("body_chars",_536),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"decimal_text":text,"escape_chars":_469,
  "decimal_data":payload,"decimal_encoded":encoded}
_233=("primary","boundary","check","minimal","chrprint")
_41=("primary","boundary","check","minimal","chrprint")
_25=("descesc","dent");_31=("binesc",)
_43=("octalesc",)
def _154(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _119(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _145(byte,mode):
 if mode=="minimal":
  return"\\t"+_119(byte)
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
  return"\\t"+_154(byte)
 return"\\t"+_154(byte)
def _104(data,mode):
 return"".join(_145(byte,mode)for byte in data).encode("ascii"
  )
def _128(mode):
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
def _68(m,mode):
 return m.group(1)
def _287(raw,mode):
 _347=mode in _41
 _395=mode in _25
 _420=mode in _31;_574=mode in _43
 if _347:
  dist=[0]*3
 elif _395:
  dist=[0]*10
 elif _420:
  dist=[0]*2
 elif _574:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;_799=0;decimal_digit_count=0
 x_count=0;_446=0;_683=0;pat=_128(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_68(m,mode)
   t_count+=token.count(116);_799+=token.count(92);x_count+=token.count(120)
   if _347:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _395:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _420:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _574:
    _446+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _683+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-_799-decimal_digit_count\
  -x_count-_446-_683
 total_digit_count=ternary_digit_count+decimal_digit_count+_446+_683
 return(t_count,ternary_digit_count,_799,decimal_digit_count,x_count
  ,_446,ent,first,_683,tuple(dist),other,total_digit_count)
def _54(data,mode,line_size,eol):
 raw=_104(data,mode)
 (t_count,ternary_digit_count,_799,decimal_digit_count,x_count,
  _446,ent,first,_683,dist,other,total_digit_count)=_287(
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
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,_799,decimal_digit_count,x_count
  ,_446,ent,first,_760,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,_683,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def _155(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _54(data,alphabet_mode,line_size,eol)
def _46(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_128(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_68(m,mode)
   if mode in _233:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _31:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _43:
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
 back=bytes(out);again,_c,_s,_l=_54(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _379(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_155(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,_783,decimal_digit_count,x_count,
  octal_digit_count,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,
  total_digit_count)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*_783,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*_647,"other_body_chars":8*
  _950,"line_crlfs":8*len(eol)*_760,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if _940 else 8*len(_486),
  "footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_46(_340,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"ternary",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  _783),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _506),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_647),("digit_distribution",
  _689),("other_body_chars",_950),("body_chars",_536),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"ternary_text":text,"escape_chars":_469,
  "ternary_data":payload,"ternary_encoded":encoded}
_95=("primary","boundary","check","minimal","chrprint")
_12=("primary","boundary","check","minimal",
 "chrprint")
_4=("ternesc",);_2=("descesc","dent")
_9=("binesc",);_11=("octalesc",)
def _76(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def _65(byte):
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
def _70(byte,mode):
 if mode=="minimal":
  return"\\q"+_65(byte)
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
  return"\\q"+_76(byte)
 return"\\q"+_76(byte)
def _51(data,mode):
 return"".join(_70(byte,mode)for byte in data).encode(
  "ascii")
def _53(mode):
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
def _36(m,mode):
 return m.group(1)
def _132(raw,mode):
 _169=mode in _12
 _347=mode in _4
 _395=mode in _2
 _420=mode in _9
 _574=mode in _11
 if _169:
  dist=[0]*4
 elif _347:
  dist=[0]*3
 elif _395:
  dist=[0]*10
 elif _420:
  dist=[0]*2
 elif _574:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;_799=0;ternary_digit_count=0
 x_count=0;_446=0;_683=0;pat=_53(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_36(m,mode)
   q_count+=token.count(113);_799+=token.count(92);x_count+=token.count(120)
   if _169:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _347:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _395:
    for c in digits:
     dist[c-48]+=1
   elif _420:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _574:
    _446+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _683+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-_799-ternary_digit_count\
  -x_count-_446-_683
 total_digit_count=quaternary_digit_count+ternary_digit_count+_446\
  +_683
 return(q_count,quaternary_digit_count,_799,ternary_digit_count,
  x_count,_446,ent,first,_683,tuple(dist),other,
  total_digit_count)
def _26(data,mode,line_size,eol):
 raw=_51(data,mode)
 (q_count,quaternary_digit_count,_799,ternary_digit_count,x_count,
  _446,ent,first,_683,dist,other,total_digit_count)=_132(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_70(byte,mode).encode("ascii")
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
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,_799,ternary_digit_count,
  x_count,_446,ent,first,_760,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_683,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _81(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _26(data,alphabet_mode,line_size,eol)
def _14(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_53(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_36(m,mode)
   if mode in _95:
    value=int(digits,4)
   elif mode in _4:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _9:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _11:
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
 back=bytes(out);again,_c,_s,_l=_26(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _160(seq,line_size=64,alphabet_mode="primary",_317
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_81(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,_783,ternary_digit_count,x_count,
  octal_digit_count,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,
  total_digit_count)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*_783,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_647,
  "other_body_chars":8*_950,"line_crlfs":8*len(eol)*_760,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _940 else 8*
  len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_14(_340,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"quaternary",data_mode,n,8*len(_505),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  _783),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  _506),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",_647),("digit_distribution",
  _689),("other_body_chars",_950),("body_chars",_536),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"quaternary_text":text,"escape_chars":_469,
  "quaternary_data":payload,"quaternary_encoded":encoded}
_244=("primary","boundary","check","minimal","chrprint")
_42=("primary","boundary","check","minimal","chrprint")
_3=("quatesc",);_22=("ternesc",)
_30=("descesc","dent");_37=("binesc",)
_39=("octalesc",)
def _150(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def _130(byte):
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
def _10(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def _152(byte,mode):
 if mode=="minimal":
  return"\\5"+_130(byte)
 if mode=="quatesc":
  return"\\q"+_0(byte)
 if mode=="ternesc":
  return"\\t"+_10(byte)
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
  return"\\5"+_150(byte)
 return"\\5"+_150(byte)
def _90(data,mode):
 return"".join(_152(byte,mode)for byte in data).encode("ascii"
  )
def _131(mode):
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
def _75(m,mode):
 return m.group(1)
def _306(raw,mode):
 _377=mode in _42
 _169=mode in _3
 _347=mode in _22
 _395=mode in _30
 _420=mode in _37;_574=mode in _39
 if _377:
  dist=[0]*5
 elif _169:
  dist=[0]*4
 elif _347:
  dist=[0]*3
 elif _395:
  dist=[0]*10
 elif _420:
  dist=[0]*2
 elif _574:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;_799=0
 quaternary_digit_count=0;x_count=0;_446=0;_683=0
 pat=_131(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_75(m,mode)
   if _377:
    five_count+=token.count(53)
   _799+=token.count(92);x_count+=token.count(120)
   if _377:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _169:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _347:
    for c in digits:
     dist[c-48]+=1
   elif _395:
    for c in digits:
     dist[c-48]+=1
   elif _420:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _574:
    _446+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _683+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-_799-quaternary_digit_count\
  -x_count-_446-_683
 total_digit_count=senary_digit_count+quaternary_digit_count+_446+_683
 return(five_count,senary_digit_count,_799,quaternary_digit_count,
  x_count,_446,ent,first,_683,tuple(dist),other,
  total_digit_count)
def _57(data,mode,line_size,eol):
 raw=_90(data,mode)
 (five_count,senary_digit_count,_799,quaternary_digit_count,x_count,
  _446,ent,first,_683,dist,other,total_digit_count)=_306(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_152(byte,mode).encode("ascii")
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
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,_799,quaternary_digit_count,
  x_count,_446,ent,first,_760,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_683,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _166(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _57(data,alphabet_mode,line_size,eol)
def _49(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_131(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_75(m,mode)
   if mode in _244:
    value=int(digits,5)
   elif mode in _3:
    value=int(digits,4)
   elif mode in _22:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _37:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _39:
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
 back=bytes(out);again,_c,_s,_l=_57(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def _350(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_166(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,_783,quaternary_digit_count,x_count,
  octal_digit_count,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,
  total_digit_count)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*_783,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_647,
  "other_body_chars":8*_950,"line_crlfs":8*len(eol)*_760,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _940 else 8*
  len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_49(_340,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"quinary",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",_783),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_506),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _647),("digit_distribution",_689),("other_body_chars",
  _950),("body_chars",_536),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"quinary_text":text,"escape_chars":_469,
  "quinary_data":payload,"quinary_encoded":encoded}
_305=("primary","boundary","check","minimal","chrprint")
_60=("primary","boundary","check","minimal","chrprint")
_23=("octesc",);_15=("septesc",)
_44=("senesc",);_33=("quinesc",)
_7=("quatesc",);_35=("ternesc",)
_34=("descesc","dent");_47=("binesc",)
_67=("octalesc",)
def _206(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def _147(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def _13(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def _8(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def _32(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def _17(byte):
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
def _217(byte,mode):
 if mode=="minimal":
  return"\\9"+_147(byte)
 if mode=="octesc":
  return"\\8"+_13(byte)
 if mode=="septesc":
  return"\\7"+_8(byte)
 if mode=="senesc":
  return"\\6"+_32(byte)
 if mode=="quinesc":
  return"\\5"+_17(byte)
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
  return"\\9"+_206(byte)
 return"\\9"+_206(byte)
def _126(data,mode):
 return"".join(_217(byte,mode)for byte in data).encode("ascii")
def _140(mode):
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
def _108(m,mode):
 return m.group(1)
def _401(raw,mode):
 _514=mode in _60;_304=mode in _23
 _205=mode in _15
 _461=mode in _44;_377=mode in _33
 _169=mode in _7
 _347=mode in _35
 _395=mode in _34;_420=mode in _47
 _574=mode in _67
 if _514:
  dist=[0]*9
 elif _304:
  dist=[0]*8
 elif _205:
  dist=[0]*7
 elif _461:
  dist=[0]*6
 elif _377:
  dist=[0]*5
 elif _169:
  dist=[0]*4
 elif _347:
  dist=[0]*3
 elif _395:
  dist=[0]*10
 elif _420:
  dist=[0]*2
 elif _574:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;nine_count=0;nonary_digit_count=0;_799=0;octonary_digit_count=0
 x_count=0;_446=0;_683=0;pat=_140(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=_108(m,mode)
   if _514:
    nine_count+=token.count(57)
   _799+=token.count(92);x_count+=token.count(120)
   if _514:
    nonary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _304:
    octonary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif _205:
    for c in digits:
     dist[c-48]+=1
   elif _461:
    for c in digits:
     dist[c-48]+=1
   elif _377:
    for c in digits:
     dist[c-48]+=1
   elif _169:
    for c in digits:
     dist[c-48]+=1
   elif _347:
    for c in digits:
     dist[c-48]+=1
   elif _395:
    for c in digits:
     dist[c-48]+=1
   elif _420:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif _574:
    _446+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    _683+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nine_count-nonary_digit_count-_799-octonary_digit_count\
  -x_count-_446-_683
 total_digit_count=nonary_digit_count+octonary_digit_count+_446+_683
 return(nine_count,nonary_digit_count,_799,octonary_digit_count,
  x_count,_446,ent,first,_683,tuple(dist),other,
  total_digit_count)
def _80(data,mode,line_size,eol):
 raw=_126(data,mode)
 (nine_count,nonary_digit_count,_799,octonary_digit_count,x_count,
  _446,ent,first,_683,dist,other,total_digit_count)=_401(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=_217(byte,mode).encode("ascii")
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
 _760=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nine_count,nonary_digit_count,_799,octonary_digit_count,
  x_count,_446,ent,first,_760,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,_683,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def _211(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return _80(data,alphabet_mode,line_size,eol)
def _58(body,mode,line_size,eol,_699):
 if not body:
  return b""if not _699 else None
 _937=[];pos=0
 for idx,ln in enumerate(_699):
  content=body[pos:pos+ln]
  if len(content)!=ln:
   return None
  pos+=ln;_937.append(content)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in _937:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(_937)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=_140(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=_108(m,mode)
   if mode in _305:
    value=int(digits,9)
   elif mode in _23:
    value=int(digits,8)
   elif mode in _15:
    value=int(digits,7)
   elif mode in _44:
    value=int(digits,6)
   elif mode in _33:
    value=int(digits,5)
   elif mode in _7:
    value=int(digits,4)
   elif mode in _35:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in _47:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in _67:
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
def _523(seq,line_size=64,alphabet_mode="primary",_317=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=_346(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,_708(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  _695=(data_bits+7)//8;data_bytes=dict_bytes+_695
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(_695*8-data_bits)).to_bytes(_695,"big")if _695 else b""
  else:
   sym=bytes(_695)
  payload=dictionary+sym;byte_pad=_695*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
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
  _486=(f"-----end {member_name}-----")
 else:
  _447=(f"-----BEGIN {member_name}-----")
  _486=(f"-----END {member_name}-----")
 _505=_447.encode()+eol;_442=_486.encode()+eol
 encoded,_536,stats,lines=_211(payload,alphabet_mode,
  line_size,eol)
 (nine_count,nonary_digit_count,_783,octonary_digit_count,x_count,
  octal_digit_count,_469,_506,_760,_555,
  max_line_len,mean_line_len,_647,_689,_950,
  total_digit_count)=stats
 _755=len(lines)
 _940=container_mode in("no_header_footer","header_footer_excluded")
 _652=b""if _940 else _505
 _637=b""if _940 else _442;body=encoded+(eol if lines else b"")
 text=_652+body+_637
 split={"header":0 if _940 else 8*len(_447),"header_crlf":0 if
  _940 else 8*len(eol),"nine_chars":8*nine_count,"nonary_digit_chars"
  :8*nonary_digit_count,"backslash_chars":8*_783,
  "octonary_digit_chars":8*octonary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*_647,
  "other_body_chars":8*_950,"line_crlfs":8*len(eol)*_760,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if _940 else 8*
  len(_486),"footer_crlf":0 if _940 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 _319=data_bits;_492=total-_319;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not _940:
   if not raw.startswith(_505):
    ok=False
   raw=raw[len(_505):]
   if not raw.endswith(_442):
    ok=False
   raw=raw[:len(raw)-len(_442)]if _442 else raw
  _340=raw
  if _340!=body:
   ok=False
  _311=_58(_340,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if _311 is None:
   ok=False;_311=b""
  _565=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(_311)!=_565:
   ok=False
  if alphabet_mode=="check":
   if len(_311)<4:
    ok=False;_311=b""
   else:
    body,chk=(_311[:-4],_311[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    _311=body
  if _311!=payload:
   ok=False
  if len(_311)!=data_bytes:
   ok=False
  fork=_311
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");_200=len(sym)*8;decoded=[]
    for t in range(n):
     shift=_200-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];_600=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;_600+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,_600))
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
 _696=((0,n,"nonary",data_mode,n,8*len(_505),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(_447,member_name,line_size,alphabet_mode,line_size,
  data_bytes,_755,len(_505),_536,_760,byte_pad,len
  (text),_536,_755,_469,len(_442),len(
  _442),len(text),line_size,data_mode,len(_505),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(_447.encode()),tuple(_486.
  encode()),tuple(b"-----END"))
 fields=(("header",len(_505)),("data_bytes",data_bytes),("lines",
  _755),("encoded_chars",_536),("line_breaks",_760),(
  "escape_count",_469),("text_bytes",len(text)),("nine_count",
  nine_count),("nonary_digit_count",nonary_digit_count),(
  "backslash_count",_783),("octonary_digit_count",
  octonary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",_506),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  _647),("digit_distribution",_689),("other_body_chars",
  _950),("body_chars",_536),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":_492,"preamble":_492,
  "payload":_319,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  _696,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*_760,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":_492,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+_760,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+_760,"archive_pad_bytes":_760,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(_755,_536,_760,_536),
  "trailer_hex":(tuple(_442),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(_505),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(_505),"main_block":len
  (_505),"file_block":len(_505),"archive_block_bytes":len(
  _505)+len(_442),"dir_offset":len(_505),
  "dir_length":_755,"offsets":(len(_505),),"header_bytes":
  _505,"nonary_text":text,"escape_chars":_469,"nonary_data"
  :payload,"nonary_encoded":encoded}
def _204(ids):
 key=tuple(ids)
 if key in _197:
  return _197[key]
 result=_6(list(ids));_197[key]=result
 return result
def _6(ids):
 freq=_468(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=_125(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=_523(ids)
 _215=float(_523(ids,alphabet_mode="octesc")["total"])
 _162=float(_523(ids,alphabet_mode="septesc")["total"])
 _338=float(_523(ids,alphabet_mode="senesc")["total"])
 _266=float(_350(ids)["total"])
 _122=float(_160(ids)["total"])
 _280=float(_379(ids)["total"])
 _247=float(_344(ids)["total"])
 _376=float(_472(ids)["total"])
 _786=float(_936(ids)["total"]);_475=float(_589(ids)["total"])
 _466=float(_641(ids)["total"])
 _501=float(_649(ids)["total"]);_913=float(js_core(ids)["total"])
 _798=float(_831(ids)["total"]);_620=float(_715(ids)["total"])
 _571=float(_758(ids)["total"]);_564=float(_741(ids)["total"])
 _544=float(_784(ids)["total"]);_752=float(_823(ids)["total"])
 _868=float(qp_core(ids)["total"]);_396=float(_509(ids)["total"])
 _742=float(_888(ids)["total"])
 _405=float(_430(ids)["total"])
 _400=float(_464(ids)["total"])
 _411=float(_512(ids)["total"])
 _381=float(_516(ids)["total"])
 _337=float(_471(ids)["total"])
 _398=float(_493(ids)["total"])
 _334=float(_427(ids)["total"])
 _605=float(_714(ids)["total"]);_718=float(_942(ids)["total"])
 _722=float(_902(ids)["total"]);_717=float(_857(ids)["total"])
 _673=float(_805(ids)["total"]);_706=float(_887(ids)["total"])
 _775=float(_909(ids)["total"]);_785=float(_875(ids)["total"])
 _697=float(_907(ids)["total"]);_746=float(_813(ids)["total"])
 _733=float(_802(ids)["total"]);_677=float(_890(ids)["total"])
 _674=float(_870(ids)["total"]);_778=float(_846(ids)["total"])
 _891=float(ar_core(ids)["total"]);_640=float(_688(ids)["total"])
 _750=float(_923(ids)["total"])
 _330=float(_482(ids)["total"])
 _759=float(_892(ids)["total"]);_581=float(_702(ids)["total"])
 _527=float(_694(ids)["total"]);_810=float(xz_core(ids)["total"])
 _495=float(_540(ids)["total"]);_757=float(_862(ids)["total"])
 _221=float(_278(ids,0.5)[0])if n else 0.0
 _518=float(_550(ids)["total"])
 _603=float(_749(ids)["total"]);_632=float(_774(ids)["total"])
 _762=float(_835(ids)["total"]);_533=float(_800(ids)["total"])
 _682=float(_935(ids)["total"])
 _345=float(_491(ids)["total"])
 _739=float(_943(ids)["total"]);_602=float(_796(ids)["total"])
 _404=float(_452(ids)["total"])
 _259=float(_365(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];elias_c=_595(ids)
 pm_c=pm_core(ids);gol=_508(ids);rans_c=_794(ids);tans_c=_763(ids)
 _795,_,_=_378(freq)
 _594=float(sum(f*_795[x]for x,f in freq.items()))
 _261=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 l_ideal=n*h_bits;_,_938=lz_bits(ids);bwt=_836(ids);ppm=_882(ids)
 ctw=_903(ids);rep=_202(ids);dmc=_869(ids)
 _651=float(_711(ids)["total"])
 _366=[("nonary",b_lz),("octonary",_215),("septenary",
  _162),("senary",_338),("quinary",_266),(
  "quaternary",_122),("ternary",_280),("decimal",
  _247),("binary",_376),("hex",_786),("octal",
  _475),("shell",_466),("regex",_501),("js",_913
  ),("css",_798),("hent",_620),("uesc",_571),("utf7",
  _564),("puny",_544),("pct",_752),("qp",_868),(
  "base91",_396),("z85",_742),("base45",_405),(
  "base62",_400),("base58",_411),("base85",_381),
  ("base16",_337),("base32",_398),("base64",_334)
  ,("yenc",_605),("xxe",_718),("uue",_722),("hqx",
  _717),("hog",_673),("grp",_706),("wad",_775),("pak"
  ,_785),("zoo",_697),("arc",_746),("lha",_733),(
  "arj",_677),("cab",_674),("rar",_778),("ar",_891),(
  "cpio",_640),("tar",_750),("7z",_330),("zip",
  _759),("zlib",_581),("gzip",_527),("xz",_810),(
  "bzip2",_495),("lzx",_757),("lznt1",_518),("lzrw",
  _603),("lzjb",_632),("lzf",_762),("lzma",_533),(
  "lzo",_682),("snappy",_345),("lz4",_739),("zstd",
  _602),("brotli",_404),("deflate",_259),("lzss",
  _651),("lzw",float(_878(ids)["total"])),("lz77",_651),(
  "adaptive_huffman",float(_270(ids))),("elias_delta",float(
  elias_c["totals"]["delta"])),("elias_gamma",float(elias_c["totals"][
  "gamma"])),("elias_omega",float(elias_c["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",_594),("shannon_length",_261),("fixed_length",
  float(n*_708(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",l_ideal),("arithmetic_terminated",l_ideal+2 if n
  else 0.0),("adaptive_arithmetic",_221),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",_938)]
 _433=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  _366)
 elems=core["elements"];counts=core["counts"];_788=counts.get("literal",0)
 rep_n=0;_656=0;token_n=_788;_389=core["archive_blocks"]
 _207=core["extra_n"];chunk_n=core["chunks"]
 def _738(vals):
  return(r12(mean_of(vals)),r12(_792(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(pop_std(vals)))
 def _713(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def _661(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];_934=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 lit_top=sorted(_934,key=lambda r:(-r[1],repr(r[0])))[:10]
 _586=sorted(_934,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=_708(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 _645=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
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
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];_436=[e[6]for e in elems]
 _251=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-l_ideal),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),token_n,_788,rep_n,_656,chunk_n,
  _389,_207,n,r12(ratio(token_n,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+_656,token_n)),_738(ml_vals),_738(of_vals)
  ,_738(_436),_713(ml_vals),_713(of_vals),_713
  (core["rep_slots"]),_713([e[2]for e in elems]),_645,(core[
  "wlit"],core["chunk_size"],core["window"]),(chunk_n,_389,
  _207),(token_n,chunk_n,n),tuple(lit_top),tuple(_586),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  savings,_661((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),_661((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",chunk_n,chunk_n),("header_block",_389,chunk_n),(
  "extra_block",_207,chunk_n),("token",token_n,token_n),(
  "literal",_788,token_n),("rep_match",rep_n,token_n),(
  "explicit_match",_656,token_n),("match",rep_n+_656,token_n)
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
 _515=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 _432,prev=[],None
 for k in ks:
  pc=_523(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   diffs_p=(0.0,)*6
  else:
   diffs_p=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  _432.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+diffs_p);prev=vals
 _388=(_251,_433,_515,tuple(_432))
 primary=per_token
 def _422(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=_523(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def _666(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 _354=[_422("line_76",line_size=76),_422("line_72",
  line_size=72),_422("no_wrapping",line_size=0),_422(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),_422
  ("minimal_nonary",alphabet_mode="minimal"),_422(
  "octonary_escape",alphabet_mode="octesc"),_422(
  "septenary_escape",alphabet_mode="septesc"),_422("senary_escape"
  ,alphabet_mode="senesc"),_422("quinary_escape",alphabet_mode=
  "quinesc"),_422("quaternary_escape",alphabet_mode="quatesc"),
  _422("ternary_escape",alphabet_mode="ternesc"),_422(
  "decimal_escape",alphabet_mode="descesc"),_422("decimal_entity",
  alphabet_mode="dent"),_422("binary_escape",alphabet_mode=
  "binesc"),_422("hex_escape",alphabet_mode="hexesc"),_422(
  "octal_escape",alphabet_mode="octalesc"),_422("shell_escape",
  alphabet_mode="shellesc"),_422("regex_escape",alphabet_mode=
  "regexesc"),_422("js_escape",alphabet_mode="jsesc"),_422(
  "css_escape",alphabet_mode="cssesc"),_422("html_entity",
  alphabet_mode="hent"),_422("chr_printable",alphabet_mode=
  "chrprint"),_422("checksum_double_sha256",alphabet_mode="check")
  ,_422("lf",line_mode="lf"),_422("longer_label",label_mode
  ="longer"),_422("no_header_footer",container_mode=
  "no_header_footer"),_422("header_footer_excluded",container_mode
  ="header_footer_excluded"),_422("crlfs_excluded",container_mode=
  "crlfs_excluded"),_422("container_excluded",container_mode=
  "data_only"),_422("data_8bit",data_mode="byte8"),_422(
  "data_utf8_newline",data_mode="utf8"),_422("data_dictionary",
  data_mode="dictionary"),_422("reversed",list(reversed(ids))),
  _422("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),_422("hapax_removed",[x for x in ids if x not in hapax]),
  _422("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  _354.append(_422(f"cap_{cap_k}_overflow",_666(
   cap_k)))
 half=n//2
 nv_rows=[_422("first_half",ids[:half]),_422("second_half",
  ids[half:]),_422("even_positions",ids[1::2]),_422(
  "odd_positions",ids[0::2])]
 if hapax:
  _771=_346(hapax)[0];_912=[x for x in ids if x!=_771]
 else:
  _912=list(ids)
 dup_ids=[]
 for x in ids:
  dup_ids.append(x)
  if x in hapax:
   dup_ids.append(x)
 _490=[_422("drop_one_hapax_type",_912),_422(
  "duplicate_hapax",dup_ids)]
 variants=(tuple(_354),tuple(nv_rows),tuple(_490))
 sgt=sgt_raw(freq)if n else{"h":0.0,"p0":0.0}
 _807=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=_567(freq)[0];katz_h=_359(freq)[0];jm_h=_577(jm_qs(freqs))
 kn_h,mkn_h,_=_579(freq);wb_h,_679,_=_630(freq)
 ent_raw,_893,sd_b=_161(ids);huff_l=ratio(_594,n)
 _720=ratio(_261,n);fixed_l=float(_708(v))if v>1 else 0.0
 _428=(_278(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(_938,n)
 lz_c=len(_588(ids)["phrases"]);lz_norm=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 ppm_esc=ratio(sum(ppm["escape_counts"].values()),n)
 ent_raw=[("nonary",ratio(b_lz,n)*ln2),("octonary",ratio(_215,n
  )*ln2),("septenary",ratio(_162,n)*ln2),("senary",ratio(
  _338,n)*ln2),("quinary",ratio(_266,n)*ln2),(
  "quaternary",ratio(_122,n)*ln2),("ternary",ratio(
  _280,n)*ln2),("decimal",ratio(_247,n)*ln2),("binary",
  ratio(_376,n)*ln2),("hex",ratio(_786,n)*ln2),("octal",
  ratio(_475,n)*ln2),("shell",ratio(_466,n)*ln2),("regex",
  ratio(_501,n)*ln2),("js",ratio(_913,n)*ln2),("css",ratio(
  _798,n)*ln2),("hent",ratio(_620,n)*ln2),("uesc",ratio(
  _571,n)*ln2),("utf7",ratio(_564,n)*ln2),("puny",ratio(
  _544,n)*ln2),("pct",ratio(_752,n)*ln2),("qp",ratio(_868,
  n)*ln2),("base91",ratio(_396,n)*ln2),("z85",ratio(_742,n)*
  ln2),("base45",ratio(_405,n)*ln2),("base62",ratio(_400,
  n)*ln2),("base58",ratio(_411,n)*ln2),("base85",ratio(
  _381,n)*ln2),("base16",ratio(_337,n)*ln2),("base32",
  ratio(_398,n)*ln2),("base64",ratio(_334,n)*ln2),("yenc"
  ,ratio(_605,n)*ln2),("xxe",ratio(_718,n)*ln2),("uue",ratio(
  _722,n)*ln2),("hqx",ratio(_717,n)*ln2),("hog",ratio(_673
  ,n)*ln2),("grp",ratio(_706,n)*ln2),("wad",ratio(_775,n)*ln2),
  ("pak",ratio(_785,n)*ln2),("zoo",ratio(_697,n)*ln2),("arc",
  ratio(_746,n)*ln2),("lha",ratio(_733,n)*ln2),("arj",ratio(
  _677,n)*ln2),("cab",ratio(_674,n)*ln2),("rar",ratio(_778
  ,n)*ln2),("ar",ratio(_891,n)*ln2),("cpio",ratio(_640,n)*ln2),
  ("tar",ratio(_750,n)*ln2),("7z",ratio(_330,n)*ln2),("zip",
  ratio(_759,n)*ln2),("zlib",ratio(_581,n)*ln2),("gzip",ratio(
  _527,n)*ln2),("xz",ratio(_810,n)*ln2),("bzip2",ratio(
  _495,n)*ln2),("lzx",ratio(_757,n)*ln2),("lznt1",ratio(
  _518,n)*ln2),("lzrw",ratio(_603,n)*ln2),("lzjb",ratio(
  _632,n)*ln2),("lzf",ratio(_762,n)*ln2),("lzma",ratio(
  _533,n)*ln2),("lzo",ratio(_682,n)*ln2),("snappy",ratio(
  _345,n)*ln2),("lz4",ratio(_739,n)*ln2),("zstd",ratio(
  _602,n)*ln2),("brotli",ratio(_404,n)*ln2),("deflate",
  ratio(_259,n)*ln2),("lzss",ratio(_651,n)*ln2),("lzw",
  ratio(_878(ids)["total"],n)*ln2),("lz77",ratio(_651,n)*ln2),(
  "adaptive_huffman",ratio(_270(ids),n)*ln2),("elias_delta",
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
  "huffman",huff_l*ln2),("shannon_length",_720*ln2),("fixed_length",
  fixed_l*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(l_ideal+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  _428*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",_807),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  _679),("perks",_358(freqs,ratio(1,v))[0]),("laplace",
  _358(freqs,1.0)[0]),("jeffreys",_358(freqs,0.5)[0]),(
  "wolpert_wolf",_358(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",nsb_raw(freqs)["primary"])]+ent_raw
 _650={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sd_bits=sd_b/ln2;entropy_comp=[]
 for label,val in ent_raw:
  val_b=val if label in _650 else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sd_bits)),r12(ratio(val_b-per_token,sd_bits))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in _893]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];_885=_691=cum_ent=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);_885+=ratio(count,v)
  _691+=ratio(k*count,n)
  _724=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);cum_ent+=_724
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  _921=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=_921
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   _885),r12(_691),r12(_724),r12(cum_ent),r12(_921),r12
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
 _712=(h_bits,per_token)
 _402=_346(x for x,f in freq.items()if f>=3);per_id=[]
 raw_tpt,raw_opt={},{}
 for ident in _402:
  f=freq[ident];p=ratio(f,n);_731= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;occ_ids=list(ids);occ_ids.remove(ident)
  _865=[x for x in ids if x!=ident]
  def leave(seq):
   _881=_468(seq)
   hb=(_125(_881)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(_523(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,_712):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,_828=leave(occ_ids);typ,_856=leave(_865)
  raw_tpt[ident]=_856[1]-_712[1];raw_opt[ident]=_828[1]-_712[1]
  _608=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(_731),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(_608),r12(ratio(_608,b_lz)))+occ+typ)
 if _402:
  _765=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  bands_e=[_346(x for x in _402 if test(raw_tpt[x]))for
   test in _765]
  _671=sorted(_402,key=lambda x:(-freq[x],repr(x)))
  _820=sorted(_402,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(raw_tpt[x]),r12(raw_opt[x])
    )
  eligible=(len(_402),stats4([raw_tpt[x]for x in _402]),
   stats4([raw_opt[x]for x in _402]),[(len(bd),bd)for bd in
   bands_e],[entry(x)for x in _671[:10]],[entry(x)for x in _820[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(_792(vals)),r12(pop_std(vals))]
  bands={"above_mean":_346(x for x,f in freq.items()if f*v>n),
   "at_mean":_346(x for x,f in freq.items()if f*v==n),
   "below_mean":_346(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"nonary":_388,"primary":r12(primary),
  "variants":variants,"entropy_comp":entropy_comp,"richness_comp":
  richness_comp,"shares":shares,"spectrum":spectrum,"eligible":eligible,
  "summary":summary,"bands":bands}
def _616(ids):
 freq=_468(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def _779():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def _488():
 out=[]
 for text in _779():
  out+=re.findall(r"analyze_results identifier-nonary-escape",text,flags=
   re.IGNORECASE)
 return out
def _171():
 return sum(len(re.findall(r"identifier-nonary-escape",t,flags=re.
  IGNORECASE))for t in _779())
def test_analyze_results_identifier_nonary_escape_total():
 ids=_100();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_nonary_escape_maximum():
 ids=_100()
 assert max(_468(ids).values())==EXPECTED_MAX_FREQUENCY
 assert _325(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_nonary_escape_minimum():
 ids=_100()
 assert min(_468(ids).values())==EXPECTED_MIN_FREQUENCY
 assert _325(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_nonary_escape_plugin():
 profile=_204(_100())
 assert profile["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_nonary_escape_primary():
 profile=_204(_100())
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
def test_analyze_results_identifier_nonary_escape_prefix():
 rows=EXPECTED_NONARY[3];prim=EXPECTED_NONARY[0];assert rows[-1][0]==EXPECTED_TOTAL
 assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_nonary_escape_variants():
 profile=_204(_100())
 assert profile["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==39
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_nonary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_nonary_escape_comp():
 profile=_204(_100())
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
def test_analyze_results_identifier_nonary_escape_spectrum():
 profile=_204(_100())
 assert profile["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_nonary_escape_eligible():
 profile=_204(_100())
 assert profile["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_nonary_escape_elig_ids():
 _821=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);_821+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(_821)==EXPECTED_ELIGIBLE[0]
 assert len(set(_821))==len(_821);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(_821);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_nonary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 _879=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert _879==sorted(_879)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_nonary_escape_summary():
 profile=_204(_100())
 assert profile["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_nonary_escape_bands():
 profile=_204(_100());assert profile["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_nonary_escape_top_shares():
 ids=_100();assert _616(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_nonary_escape_top10():
 freq=_468(_100())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_nonary_escape_bottom10():
 freq=_468(_100())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_nonary_escape_dist():
 freq=_468(_100())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_nonary_escape_probes():
 gamma=0.5772156649015328606;assert abs(digamma(1)+gamma)<1e-9
 assert abs(_915(1)-math.pi**2/6)<1e-9;assert _188(5)=="00101"
 assert _189(5)=="01101";assert _239(4)=="101000"
 assert _77(1)==[0];assert _77(2)==[1]
 assert _77(3)==[0,0];assert _77(4)==[1,0]
 assert _173(0)==8
 assert _211(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,0,0,-
  1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0),0,0),[])
 assert _211(b"\x00","primary",64,b"\r\n")[0]==b"\\9000"
 assert _211(b"Hello","primary",64,b"\r\n")[0]==b"\\9080\\9122\\9130"b"\\9130\\9133"
 assert _211(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\9000\\9313"
 assert _211(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]==b"\\90\\91\\911\\9313"
 assert _211(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert _211(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert _211(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert _211(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\9112\\9000"
 assert _58(b"\\9000\r\n","primary",64,b"\r\n",[5])==b"\x00"
 assert _58(b"\\9080\\9122\r\n","primary",64,b"\r\n",[10]
  )==b"He"
 assert _58(b"\\9313\r\n","primary",64,b"\r\n",[5])==b"\xff"
 assert _58(b"\\9314\r\n","primary",64,b"\r\n",[5])is None
 assert _58(b"\\9888\r\n","primary",64,b"\r\n",[5])is None
 assert _58(b"\\9009\r\n","primary",64,b"\r\n",[5])is None
 assert _58(b"\\9999\r\n","primary",64,b"\r\n",[5])is None
 assert _58(b"\\x000\r\n","primary",64,b"\r\n",[5])is None
 assert _58(b"9000\r\n","primary",64,b"\r\n",[4])is None
 assert _58(b"\\900\r\n","primary",64,b"\r\n",[4])is None
 assert _58(b"\\90\\91\\911\\9313\r\n","minimal",64,
  b"\r\n",[15])==b"\x00\x01\x0a\xff"
 assert _58(b"\\900\r\n","minimal",64,b"\r\n",[4])is None
 assert _58(b"\\8000\\8377\r\n","octesc",64,b"\r\n",[10])\
  ==b"\x00\xff"
 assert _58(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert _58(b"\\7000\\7513\r\n","septesc",64,b"\r\n",[10]
  )==b"\x00\xff"
 assert _58(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert _58(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert _58(b"\\t100111\r\n","ternesc",64,b"\r\n",[8])is None
 assert _211(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert _58(b"\\50000\\52010\r\n","quinesc",64,b"\r\n",[
  12])==b"\x00\xff"
 assert _211(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert _58(b"\\q0000\\q3333\r\n","quatesc",64,b"\r\n",[
  12])==b"\x00\xff"
 assert _58(b"Hi&<>$'\\9112\\9000\r\n","chrprint",64,
  b"\r\n",[17])==b"Hi&<>$'\\\x00"
 assert _58(b"\\9000 \r\n","primary",64,b"\r\n",[6])is None
 assert _58(b"\\9000\t\r\n","primary",64,b"\r\n",[6])is None
 assert _58(b"\xff\\9000\r\n","primary",64,b"\r\n",[6])is None
 _735=_211(b"foob","check",64,b"\r\n")
 _877=_58(_735[0]+b"\r\n","check",64,b"\r\n",[
  len(r)for r in _735[3]])
 assert _877[:4]==b"foob";assert len(_877)==8
 single=_523(["a","a","a","a","a"]);assert single["decode_ok"]is True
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
 pair=_523(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"];core=_523(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 _928=_523([f"x{i}"for i in range(70)]);assert _928["chunks"]==1
 assert _928["decode_ok"]is True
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
  assert _523(seq,**kw)["decode_ok"]is True,kw
 assert _350(seq)["decode_ok"]is True
 assert _160(seq)["decode_ok"]is True
 assert _379(seq)["decode_ok"]is True
 assert _641(seq)["decode_ok"]is True
 assert _649(seq)["decode_ok"]is True;assert js_core(seq)["decode_ok"]is True
 assert _831(seq)["decode_ok"]is True;assert _715(seq)["decode_ok"]is True
 assert _784(seq)["decode_ok"]is True;assert _823(seq)["decode_ok"]is True
 assert _509(seq)["decode_ok"]is True;assert _888(seq)["decode_ok"]is True
 assert _430(seq)["decode_ok"]is True
 assert _430(seq)["decode_ok"]is True
 assert _464(seq)["decode_ok"]is True;assert _909(seq)["decode_ok"]is True
 assert _875(seq)["decode_ok"]is True;assert _813(seq)["decode_ok"]is True
 assert _890(seq)["decode_ok"]is True;assert _870(seq)["decode_ok"]is True
 assert _846(seq)["decode_ok"]is True;assert ar_core(seq)["decode_ok"]is True
 assert _688(seq)["decode_ok"]is True
 assert _482(seq)["decode_ok"]is True;assert _892(seq)["decode_ok"]is True
 assert _702(seq)["decode_ok"]is True;assert _694(seq)["decode_ok"]is True
 assert xz_core(seq)["decode_ok"]is True;assert _540(seq)["decode_ok"]is True
 assert _862(seq)["decode_ok"]is True;assert _550(seq)["decode_ok"]is True
 assert _774(seq)["decode_ok"]is True;assert _835(seq)["decode_ok"]is True
 assert _800(seq)["decode_ok"]is True;assert _935(seq)["decode_ok"]is True
 assert _491(seq)["decode_ok"]is True;assert _943(seq)["decode_ok"]is True
 assert _796(seq)["decode_ok"]is True
 assert _452(seq)["decode_ok"]is True
 assert _365(seq)["decode_ok"]is True
 assert _711(seq)["decode_ok"]is True;assert ah_core(seq)["decode_ok"]is True
 assert _270(seq)==ah_core(seq)["total"];empty=_204([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["nonary"][3]==()
 _806=_204(["a"]*20);assert _806["eligible"][0]==1
 assert _806["plugin"][0]==0.0;assert _806["primary"]>0.0
 _743=["a","b","a","c","a","b"];mixed=_204(_743)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert pm_core(seq)["decode_ok"]is True
 assert _508(seq)["decode_ok"]is True
 assert _763(seq)["decode_ok"]is True;assert _794(seq)["decode_ok"]is True
 assert _595(seq)["decode_ok"]is True;assert _878(seq)["decode_ok"]is True
def test_analyze_results_identifier_nonary_escape_first_last():
 ids=_100();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert _488()==EXPECTED_DOC_ANCHORS
 assert _171()==EXPECTED_DOC_OCCURRENCES
