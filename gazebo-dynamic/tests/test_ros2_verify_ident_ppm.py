import ast,collections,math,os,unittest
# Distinct case-sensitively; PPM prediction-by-partial-matching profile.
# PPM-B convention: symbol (c-1/2)/T, escape D/(2T); these already sum to 1
# over seen symbols plus escape, so renormalization factor is 1.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def psi(x):
 r=0.0
 while x<10:
  r-=1.0/x; x+=1.0
 return r+math.log(x)-1/(2*x)-1/(12*x*x)+1/(120*x**4)-1/(252*x**6)
def G(k):
 return psi(k)+0.5*((-1)**k)*(psi((k+1)/2)-psi(k/2))
GRID=[10**(-3+0.25*j) for j in range(17)]
def nsb(fs):
 fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs); vals=[]
 for a in GRID:
  A=N+V*a
  E=psi(A+1)-sum(((f+a)/A)*psi(f+a+1) for f in fs)
  L=math.lgamma(V*a)-math.lgamma(N+V*a)+sum(math.lgamma(f+a)-math.lgamma(a) for f in fs)
  vals.append((L,E))
 mx=max(v[0] for v in vals); ex=[math.exp(v[0]-mx) for v in vals]; tot=sum(ex)
 return sum(ex[j]/tot*vals[j][1] for j in range(17))
def post_ent(fs,a):
 fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs); A=N+V*a
 return psi(A+1)-sum(((f+a)/A)*psi(f+a+1) for f in fs)
def wb(fs):
 fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs)
 V1=sum(1 for f in fs if f==1)
 R=V1/(N+V1) if N+V1 else 0.0
 Hwb=-sum((f/(N+V1))*math.log(f/(N+V1)) for f in fs) if N+V1 else 0.0
 Hfull=Hwb+(R*math.log(V1/R) if V1>0 and R>0 else 0.0)
 return Hwb,Hfull,R
D0=0.75
def kn(fs):
 fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs)
 lam=D0*V/N if N else 0.0
 q=[max(f-D0,0)/N+lam/V if N and V else 0.0 for f in fs]
 Hkn=-sum(v*math.log(v) for v in q if v>0)
 Vk=collections.Counter(fs); V1=Vk.get(1,0); V2=Vk.get(2,0); V3=Vk.get(3,0); V4=Vk.get(4,0)
 Y=V1/(V1+2*V2) if V1+2*V2 else 0.0
 D1=1-2*Y*V2/V1 if V1 else 0.0
 D2=2-3*Y*V3/V2 if V2 else 0.0
 D3=3-4*Y*V4/V3 if V3 else 0.0
 c1=min(max(D1,0.0),1.0); c2=min(max(D2,0.0),2.0); c3=min(max(D3,0.0),3.0)
 def Df(f): return c1 if f==1 else (c2 if f==2 else c3)
 lamm=sum(Df(f) for f in fs)/N if N else 0.0
 qm=[max(f-Df(f),0)/N+lamm/V if N and V else 0.0 for f in fs]
 Hm=-sum(v*math.log(v) for v in qm if v>0)
 return Hkn,Hm,lam,(Y,D1,D2,D3,c1,c2,c3,lamm),q,qm
def inventory(src_text):
 occ=[]
 for node in ast.walk(ast.parse(src_text)):
  name=None
  if isinstance(node,ast.Name): name=node.id
  elif isinstance(node,ast.arg): name=node.arg
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): name=node.name
  elif isinstance(node,ast.Attribute): name=node.attr
  elif isinstance(node,ast.keyword) and node.arg: name=node.arg
  if name is not None: occ.append((node.lineno,node.col_offset,len(occ),name))
 x=[o[3] for o in sorted(occ)]
 freq=collections.Counter(x); V=len(freq); N=len(x); xs=sorted(freq.values()); r12=lambda v: round(v,12)
 mu=N/V if V else 0.0; med=med7(xs) if V else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/V) if V else 0.0
 Vk=collections.Counter(freq.values()); V1=Vk.get(1,0); V2=Vk.get(2,0)
 fs=list(freq.values()); ps={v:f/N for v,f in freq.items()} if N else {}
 H=-sum(p*math.log(p) for p in ps.values())
 eff=math.exp(H); lnV=math.log(V) if V>0 else 0.0; ev=H/lnV if V>1 else 0.0
 K0=5; d0=0.75
 def katz(fs,K=K0,d=d0,ws=None,Nq=None,Vu=None):
  fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs)
  if ws is None: u=[1/(Vu or V)]*V
  else:
   tot=sum(ws); u=[w/tot if tot else 0.0 for w in ws]
  S=[i for i,f in enumerate(fs) if f>K]; B=[i for i,f in enumerate(fs) if f<=K]
  q=[0.0]*V
  for i in S: q[i]=(fs[i]-d)/(Nq or N)
  sumS=sum(q[i] for i in S); R=1-sumS
  if B:
   alpha=R/sum(u[i] for i in B) if sum(u[i] for i in B) else 0.0
   for i in B: q[i]=alpha*u[i]
  else:
   alpha=0.0
   if sumS: q=[v/sumS for v in q]
  Hk=-sum(v*math.log(v) for v in q if v>0)
  return Hk,alpha,R,q,len(S),len(B)
 def sb(fs,K=5,alpha=0.4,ws=None,Ns=None,Vu=None):
  fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs)
  if ws is None: u=[1/(Vu or V)]*V
  else:
   tot=sum(ws); u=[w/tot if tot else 0.0 for w in ws]
  r=[f/(Ns or N) if f>K else alpha*u[i] for i,f in enumerate(fs)]
  Z=sum(r); q=[v/Z if Z else 0.0 for v in r]
  Hk=-sum(v*math.log(v) for v in q if v>0)
  ns=sum(1 for f in fs if f>K)
  return Hk,Z,q,r,ns,V-ns
 def sgt(fs,klim=10,weighted=False,useZ=True,force_b=None,p0v=None,mode=None):
  fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs)
  Vk2=collections.Counter(fs); obs=sorted(Vk2)
  Z={}
  for j,k in enumerate(obs):
   qv=obs[j-1] if j>0 else 0
   tv=obs[j+1] if j+1<len(obs) else 2*k-qv
   Z[k]=2*Vk2[k]/(tv-qv) if tv>qv else 0.0
  pts=[k for k in obs if k<=klim]
  xs=[math.log(k) for k in pts]
  ys=[math.log(Z[k]) if useZ else math.log(Vk2[k]) for k in pts]
  if force_b is not None:
   b=force_b; a=sum(y-b*x for x,y in zip(xs,ys))/len(xs) if xs else 0.0
  elif len(pts)<2:
   b=0.0; a=ys[0] if ys else 0.0
  elif weighted:
   ws=[Vk2[k] for k in pts]; sw=sum(ws)
   mx=sum(w*x for w,x in zip(ws,xs))/sw; my=sum(w*y for w,y in zip(ws,ys))/sw
   den=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
   b=sum(w*(x-mx)*(y-my) for w,x,y in zip(ws,xs,ys))/den if den else 0.0
   a=my-b*mx
  else:
   mx=sum(xs)/len(xs); my=sum(ys)/len(ys)
   den=sum((x-mx)**2 for x in xs)
   b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/den if den else 0.0
   a=my-b*mx
  def fstar(k):
   if mode=="raw":
    kt=(k+1)*Vk2.get(k+1,0)/Vk2[k] if Vk2.get(k) else 0.0
    return kt if Vk2.get(k+1,0)>0 else (k+1)*(1+1/k)**b
   if mode=="none": return float(k)
   return (k+1)*(1+1/k)**b
  fstars=[fstar(f) for f in fs]; tot=sum(fstars)
  p0=p0v if p0v is not None else (Vk2.get(1,0)/N if N else 0.0)
  q=[(1-p0)*v/tot if tot else 0.0 for v in fstars]
  Hk=-sum(v*math.log(v) for v in q if v>0)
  resid=[y-(a+b*x) for x,y in zip(xs,ys)]
  my=sum(ys)/len(ys) if ys else 0.0
  ss_tot=sum((y-my)**2 for y in ys); ss_res=sum(r*r for r in resid)
  R2=1-ss_res/ss_tot if ss_tot else 0.0
  return Hk,p0,a,b,q,fstars,pts,Z,R2,resid
 Hsgt_c,p0_sgt,_,_,_,_,_,_,_,_=sgt(fs)
 Hfull_sgt=Hsgt_c+(-p0_sgt*math.log(p0_sgt/V1) if p0_sgt>0 and V1>0 else 0.0)
 def huff(weights):
  # weights: dict id->weight>0
  ids=sorted(weights); V=len(ids)
  if V==0: return {},{},[]
  if V==1: return {ids[0]:1},{ids[0]:"0"},[]
  heapq=__import__("heapq")
  heap=[]; seq=V; merges=[]
  for rank,i in enumerate(ids):
   heapq.heappush(heap,(weights[i],0,i,rank,("leaf",i)))
  while len(heap)>1:
   w1,h1,m1,s1,n1=heapq.heappop(heap)
   w2,h2,m2,s2,n2=heapq.heappop(heap)
   merges.append(w1+w2)
   heapq.heappush(heap,(w1+w2,1+max(h1,h2),min(m1,m2),seq,("node",n1,n2))); seq+=1
  lengths={}; codes={}
  def walk(node,depth,code):
   if node[0]=="leaf": lengths[node[1]]=depth; codes[node[1]]=code
   else:
    walk(node[1],depth+1,code+"0"); walk(node[2],depth+1,code+"1")
  walk(heap[0][4],0,"")
  return lengths,codes,merges
 def canon(lengths):
  out={}; code=0; prev=None
  for i in sorted(lengths,key=lambda v:(lengths[v],v)):
   l=lengths[i]
   if prev is not None: code=(code+1)<<(l-prev)
   out[i]=format(code,"0%db"%l) if l else ""
   prev=l
  return out
 def L_of(weights,lengths):
  tot=sum(weights.values())
  return sum(weights[i]*lengths[i] for i in weights)/tot if tot else 0.0
 def Hbits_of(weights):
  tot=sum(weights.values())
  return -sum((w/tot)*math.log2(w/tot) for w in weights.values() if w>0) if tot else 0.0
 lengths,codes,merges=huff(dict(freq))
 can=canon(lengths)
 Lhuff=L_of(dict(freq),lengths)
 Hbits=H/math.log(2); base=Hbits
 # cumulative intervals primary order
 CumI={}; acc=0.0
 for v in sorted(freq): CumI[v]=acc; acc+=ps[v]
 Lideal=N*Hbits; Lterm=Lideal+2
 Lint=(math.ceil(Lideal)+1) if N>0 else 0
 def adaptive(seq,alpha,Vv):
  counts=collections.Counter(); tot=0.0
  for t,tok in enumerate(seq,1):
   tot+=-math.log2((counts[tok]+alpha)/(t-1+alpha*Vv))
   counts[tok]+=1
  return tot
 A05=adaptive(x,0.5,V)
 def lz78(seq,Vv=None):
  if Vv is None: Vv=len(set(seq))
  dic={():0}; phrases=[]; i=0; bounds=[]; reuse=collections.Counter()
  while i<len(seq):
   j=i; cur=()
   while j<len(seq) and cur+(seq[j],) in dic:
    cur=cur+(seq[j],); j+=1
   if j<len(seq):
    phrase=cur+(seq[j],)
    bounds.append(len(dic)); reuse[cur]+=1
    phrases.append((phrase,True)); dic[phrase]=len(dic); i=j+1
   else:
    if cur: phrases.append((cur,False))
    i=j
  c=len(phrases); complete=sum(1 for _,ok in phrases if ok)
  lit=math.ceil(math.log2(max(Vv,1))) if Vv>1 else 0
  B=sum(math.ceil(math.log2(max(b,1)))+lit for b in bounds)
  if c>complete: B+=math.ceil(math.log2(max(len(dic),1)))
  return phrases,c,complete,B,dic,reuse
 phrases,c0,comp0,B0,dic0,reuse0=lz78(x,V)
 SENT="\x00sentinel"
 def bwt(seq,sentinel_first=True,use_sentinel=True,mtf_init=None):
  seq=list(seq)
  # cyclic-rotation order via rank doubling (sentinel unique when present)
  sseq=seq+[SENT] if use_sentinel else list(seq)
  n=len(sseq)
  if n==0:
   order=[]; L=[]; primary=0
  else:
   def symkey(sym):
    if sym==SENT: return (0,"") if sentinel_first else (2,"")
    return (1,str(sym))
   uniq=sorted(set(sseq),key=symkey)
   rank={sym:i for i,sym in enumerate(uniq)}
   ranks=[rank[sym] for sym in sseq]
   order=list(range(n)); k=1
   while True:
    order.sort(key=lambda i:(ranks[i],ranks[(i+k)%n]))
    newr=[0]*n
    for j in range(1,n):
     a,b=order[j-1],order[j]
     newr[b]=newr[a]+(1 if (ranks[a],ranks[(a+k)%n])<(ranks[b],ranks[(b+k)%n]) else 0)
    ranks=newr
    if ranks[order[-1]]==n-1 or k>=n: break
    k*=2
   if not use_sentinel:
    # ties by rotation offset: stable within equal ranks
    order=sorted(order,key=lambda i:(ranks[i],i))
   L=[sseq[i-1] for i in order]
   primary=order.index(0)
  runs=[]
  for sym in L:
   if runs and runs[-1][0]==sym: runs[-1]=(sym,runs[-1][1]+1)
   else: runs.append((sym,1))
  if mtf_init is None:
   alpha=([SENT] if use_sentinel else [])+sorted(set(seq),key=str)
  else: alpha=list(mtf_init)
  lst=list(alpha); mtf=[]
  for sym in L:
   j=lst.index(sym); mtf.append(j); lst.pop(j); lst.insert(0,sym)
  M=len(L)
  Hmtf=-sum((c/M)*math.log2(c/M) for c in collections.Counter(mtf).values()) if M else 0.0
  Bmtf=M*Hmtf
  return L,primary,runs,mtf,Bmtf
 L0,primary0,runs0,mtf0,Bmtf0=bwt(x)
 R0=len(runs0)
 def ppm(seq,K=2,method="C",update_all=True,Vm1=None):
  seq=list(seq); n=len(seq)
  Vfin=len(set(seq))
  if Vm1 is None: Vm1=Vfin
  counts={o:{} for o in range(K+1)}
  bits=[]; orders=[]; esc=collections.Counter()
  for t,tok in enumerate(seq):
   prob=1.0; coded=None
   for o in range(K,-1,-1):
    if o>t: esc[o]+=1; continue
    ctx=tuple(seq[t-o:t]) if o else ()
    d=counts[o].get(ctx)
    if not d: esc[o]+=1; continue
    T=sum(d.values()); D=len(d); c=d.get(tok,0)
    if method=="C": psym=c/(T+D) if c else 0.0; pesc=D/(T+D)
    elif method=="A": psym=c/(T+1) if c else 0.0; pesc=1/(T+1)
    elif method=="B":
     # symbol (c-1/2)/T, escape D/(2T); renormalize stated: divide by
     # sum_sym (c-1/2)/T + D/(2T) = (T-D/2)/T + D/(2T) = 1
     psym=(c-0.5)/T if c else 0.0; pesc=D/(2*T)
    else: psym=(2*c-1)/(2*T) if c else 0.0; pesc=D/(2*T)
    if c>0:
     prob*=psym; coded=o; break
    prob*=pesc; esc[o]+=1
   if coded is None:
    prob*=1/Vm1 if Vm1 else 1.0; coded=-1
   bits.append(-math.log2(prob) if prob>0 else 0.0); orders.append(coded)
   upd=range(K+1) if update_all else range(coded if coded>=0 else 0,-1,-1)
   for o in upd:
    if o>t: continue
    ctx=tuple(seq[t-o:t]) if o else ()
    d=counts[o].setdefault(ctx,collections.Counter()); d[tok]+=1
  return sum(bits),bits,orders,esc,counts
 Bppm0,bits0,orders0,esc0,counts0=ppm(x)
 base=Bppm0/N if N else 0.0
 Hsb_c=sb(fs)[0]; Hkatz_c=katz(fs)[0]
 Hjm_c=-sum(((0.9)*(f/N)+0.1/V)*math.log((0.9)*(f/N)+0.1/V) for f in fs)
 Hkn_c,Hmkn,lam_kn,mkn_info,_,_=kn(fs)
 beff=math.exp(base); bev=base/lnV if V>1 else 0.0
 corr=base-H
 qs=dict(ps)
 def KL(a,b):
  return sum(a[v]*math.log(a[v]/b[v]) for v in a if a[v]>0 and b[v]>0)
 mids={v:(ps[v]+qs[v])/2 for v in ps}
 jsd=0.5*KL(ps,mids)+0.5*KL(qs,mids)
 C=1-V1/N if N else 0.0
 sh={v:(0 if ps[v]>=1 else math.ceil(-math.log2(ps[v]))) for v in freq}
 fixed=math.ceil(math.log2(V)) if V>1 else 0
 coded_counts=[orders0.count(o) for o in (2,1,0,-1)]
 esc_counts=[esc0.get(o,0) for o in (2,1,0)]
 pt=[2**(-b) for b in bits0]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Bppm0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0)
  +tuple(v for o in (2,1,0,-1) for v in (orders0.count(o),orders0.count(o)/N if N else 0.0))
  +tuple(esc0.get(o,0) for o in (2,1,0))
  +(sum(esc0.values())/N if N else 0.0,
   sum(bits0)/N if N else 0.0,med7(sorted(bits0)) if bits0 else 0.0,
   math.sqrt(sum((b-base)**2 for b in bits0)/N) if N else 0.0,
   min(bits0) if bits0 else 0.0,max(bits0) if bits0 else 0.0,
   sum(pt)/N if N else 0.0,med7(sorted(pt)) if pt else 0.0,
   min(pt) if pt else 0.0,max(pt) if pt else 0.0,
   Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
   Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
   B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
   Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0)
 comp_rows=[tuple(r12(v) for v in (Bppm0-Tx,Bppm0/Tx if Tx else 0.0,Tx-Bppm0)) for Tx in totals]
 dist=sorted(collections.Counter(math.floor(b) for b in bits0).items())
 maxb=max(bits0) if bits0 else 0.0; minb=min(bits0) if bits0 else 0.0
 cw_top=([(x[i],orders0[i],r12(bits0[i])) for i in range(min(10,N))],
  [(x[i],orders0[i],r12(bits0[i])) for i in range(max(0,N-10),N)])
 cw_bot=((sum(1 for b in bits0 if b==maxb),
   sorted(set(x[i] for i in range(N) if bits0[i]==maxb))[:10]),
  (sum(1 for b in bits0 if b==minb),
   sorted(set(x[i] for i in range(N) if bits0[i]==minb))[:10]))
 # context inventory
 inv=[]
 for o in (0,1,2):
  ctxs=counts0[o]
  succ=[len(d) for d in ctxs.values()]
  inv.append(tuple(r12(v) for v in (len(ctxs),sum(sum(d.values()) for d in ctxs.values()),
   sum(succ)/len(succ) if succ else 0.0,max(succ) if succ else 0,
   sum(1 for d in ctxs.values() if sum(d.values())==1)/len(ctxs) if ctxs else 0.0)))
 def top_ctx(o):
  items=sorted(counts0[o].items(),key=lambda kv:(-sum(kv[1].values()),kv[0]))[:10]
  return [(ctx,sum(d.values()),len(d)) for ctx,d in items]
 max_ids=(inv,top_ctx(2)); min_ids=top_ctx(1)
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  cum=sum(bits0[:k])
  row=[k,cum,cum/k if k else 0.0]
  row+=[cum-prev,cum/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cum
 merges=pref
 def var_row(seq,**kw):
  B2,b2,o2,e2,_=ppm(seq,**kw)
  n=len(seq); K2=kw.get("K",2)
  return tuple(r12(v) for v in (B2/n if n else 0.0,
   (B2/n-Hbits) if n else 0.0,
   o2.count(K2)/n if n else 0.0,sum(e2.values())/n if n else 0.0,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,K=0),var_row(x,K=1),var_row(x,K=3),var_row(x,K=4),
  var_row(x,method="A"),var_row(x,method="B"),var_row(x,method="D"),
  var_row(x,update_all=False),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<=2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10)),
  var_row(x,Vm1=V1),var_row(x,Vm1=V+V1),var_row(x,Vm1=2*V)]
 dd=[tuple(r12(v) for v in (N/2,Bppm0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Bppm0/(2*N) if N else 0.0)),
  tuple(r12(v) for v in (V1,math.ceil(math.log2(V1)) if V1>1 else 0)),
  tuple(r12(v) for v in (V-V1,math.ceil(math.log2(V-V1)) if V-V1>1 else 0))]
 grids=[]
 neigh=()
 dd=[]
 variants=[]
 fs_add=fs+[1]; fs_rem=list(fs)
 if 1 in fs_rem: fs_rem.remove(1)
 sens=[]
 for fs2 in (fs_add,fs_rem):
  w2={}
  for j,f in enumerate([f for f in fs2 if f>0]): w2["\x00%d"%j]=f
  # rebuild with distinct ids preserving freq multiset only for L/H/max
  l2,_,_=huff(w2); L2=L_of(w2,l2); Hb2=Hbits_of(w2)
  sens.append(tuple(r12(v) for v in (L2,L2-base,L2/base if base else 0.0,
   Hb2,Hb2-Hbits,(L2-Hb2)-(base-Hbits),max(l2.values()) if l2 else 0)))
 P=sum(f*(f-1) for f in fs)
 lamz=2*V2/V1 if V1 else 0.0; qz=1-math.exp(-lamz)
 Sz=V/qz if qz>0 else float(V)
 Sc=V+V1*V1/(2*V2) if V2>0 else V+V1*(V1-1)/2
 Sbc=V+V1*(V1-1)/(2*(V2+1))
 A10=sum(k*Vk.get(k,0) for k in range(1,11)); B10=sum(k*(k-1)*Vk.get(k,0) for k in range(1,11))
 Scb=V+A10*A10/B10 if B10>0 else float(V)
 g2raw=(V/C)*P/(N*(N-1))-1 if N>1 and C>0 else 0.0
 Scl=V/C+N*(1-C)/C*max(g2raw,0.0) if C>0 else float(V)
 Set=V+sum(((-1)**(k+1))*Vk.get(k,0) for k in range(1,11))
 Sj1=V+V1*(N-1)/N if N else float(V)
 Sj2=V+V1*(2*N-3)/N-V2*(N-2)**2/(N*(N-1)) if N>1 else float(V)
 Sboot=V+sum((1-f/N)**N for f in fs) if N else 0.0
 B1=(V-1)/(2*N) if N else 0.0
 B2=(1/(12*N*N))*(1-sum(N/f for f in fs)) if N else 0.0
 Hg=math.log(N)-(1/N)*sum(f*G(f) for f in fs) if N else 0.0
 S2=sum((f/N)**2 for f in fs) if N else 0.0
 Dhs=S2-1/V if V else 0.0
 lamhs=min(1.0,max(0.0,(1-S2)/((N-1)*Dhs))) if N>1 and Dhs>0 else 0.0
 Hhs=-sum((lamhs/V+(1-lamhs)*f/N)*math.log(lamhs/V+(1-lamhs)*f/N) for f in fs) if N and V else 0.0
 Hcs=0.0
 for f in fs:
  qq=C*f/N if N else 0.0; dd=1-(1-qq)**N if N else 0.0
  Hcs+=-qq*math.log(qq)/dd if qq>0 and dd>0 else 0.0
 M2=sum((f/N)*(math.log(f/N)**2) for f in fs) if N else 0.0
 varb=(M2-H*H)/N+(V-1)/(2*N*N) if N else 0.0
 sdb=math.sqrt(varb) if varb>0 else 0.0
 loo=[]
 for v in freq:
  fs2=[freq[u]-1 if u==v else freq[u] for u in freq]; fs2=[f for f in fs2 if f>0]
  Np=sum(fs2); Hp=-sum((f/Np)*math.log(f/Np) for f in fs2) if Np else 0.0
  loo.append(freq[v]*Hp)
 jack=N*H-(N-1)*(sum(loo)/N) if N else 0.0
 Hwb_c,Hfull_c,R_c=wb(fs)
 ent_comps=[(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
  post_ent(fs,1/math.sqrt(N)) if N else 0.0,nsb(fs),H+B1,H+B1+B2,Hg,Hhs,Hcs,sdb,jack,S2,1-S2,
  -math.log(S2) if S2>0 else 0.0,max(fs)/N if N else 0.0]
 rich_comps=[Sc,Sbc,Sz,Scb,Scl,Set,Set,Sj1,Sj2,Sboot,V/C if C>0 else float(V),
  (V-1)/math.log(N) if N>1 else 0.0,V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 ent_pairs=[tuple(r12(v) for v in (c/math.log(2)-Hbits,
  (c/math.log(2))/Hbits if Hbits else 0.0,
  c/math.log(2)-base,
  (c/math.log(2))/base if base else 0.0,
  (c-H)/sdb if sdb else 0.0)) for c in ent_comps]
 rich_pairs=[tuple(r12(v) for v in (c-eff,c/eff if eff else 0.0,
  c-2**base,c/(2**base))) for c in rich_comps]
 comp=tuple(r12(v) for v in ent_comps+rich_comps)+tuple(r12(v) for v in (
  V1/V if V else 0.0,V2/V if V else 0.0,(V-V1)/V if V else 0.0,
  V1/N if N else 0.0,2*V2/N if N else 0.0))
 spectrum=[]; ct=0; ck=0; cs1=0.0; cs2=0.0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs; qk=0.0
  sh1=(obs*(k/N)*(-math.log(k/N))/H) if N and H and k<N else 0.0
  sh2=(obs*(-qk*math.log(qk))/base) if qk>0 and base else 0.0
  cs1+=sh1; cs2+=sh2
  ids_k=[v for v,f in freq.items() if f==k]
  ib=sum(bits0[i] for i in range(N) if x[i] in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/Bppm0) if Bppm0 else 0.0,
   r12(sum(-math.log2(ps[v]) for v in ids_k)/len(ids_k)) if ids_k else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(bits0[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/Bppm0) if Bppm0 else 0.0,
  r12(sum(-math.log2(ps[v]) for v in ids_g)/len(ids_g)) if ids_g else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   B2,b2,o2,e2,_=ppm(seq2)
   return Hb2,B2/N2 if N2 else 0.0,o2.count(2)/N2 if N2 else 0.0,sum(e2.values())/N2 if N2 else 0.0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),r12(sum(bits0[i] for i in range(N) if x[i]==v)/f),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-base),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-base),r12(At),r12(Rt)))
  E.append((v,f,Ht-base,Ho-base))
 agg=(len(E),summ([e[2] for e in E]),summ([e[3] for e in E]))
 db=[sorted(e[0] for e in E if e[2]<-0.1),
  sorted(e[0] for e in E if -0.1<=e[2]<-0.01),
  sorted(e[0] for e in E if -0.01<=e[2]<0),
  sorted(e[0] for e in E if 0<=e[2]<0.01),
  sorted(e[0] for e in E if 0.01<=e[2]<0.1),
  sorted(e[0] for e in E if e[2]>=0.1)]
 agg2=(tuple(len(v) for v in db),tuple(db),
  [(e[0],e[1],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(e[0],e[1],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  fam,comp_rows,dist,cw_top,cw_bot,max_ids,min_ids,merges,fulls,dd,grids,sens,x[:10],x[-10:],comp,ent_pairs,rich_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 2371.530094313088, 6.66160138852, 0.597715616797, 1.098569735529, 0.910274484777, 21, 0.058988764045, 57, 0.160112359551, 178, 0.5, 100, 0.280898876404, 335, 278, 100, 2.002808988764, 6.66160138852, 7.357552004618, 3.035925674569, 0.263034405834, 11.559018523347, 0.08479562152, 0.006097560976, 0.000331427624, 0.833333333333, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625), [(-120.469905686912, 0.951657341217, 120.469905686912), (-476.469905686912, 0.832700173565, 476.469905686912), (195.530094313088, 1.089857580107, -195.530094313088), (212.786759579609, 1.098569735529, -212.786759579609), (210.786759579609, 1.097552891263, -210.786759579609), (-448.469905686912, 0.840968118551, 448.469905686912), (234.728520245671, 1.109850405903, -234.728520245671)], [(0, 15), (1, 25), (2, 14), (3, 13), (4, 25), (5, 47), (6, 30), (7, 37), (8, 65), (9, 45), (10, 34), (11, 6)], ([('EXPECTED_SUBSCRIBE', -1, 6.643856189775), ('EXPECTED_PUBLISH', -1, 7.643856189775), ('EXPECTED_SUBSCRIBE', 0, 2.0), ('ROS2_ARTIFACT_NAMES', -1, 8.965784284662), ('ROS2_ARTIFACT_SUFFIXES', -1, 7.866248611111), ('REQUIRED', -1, 7.813781191217), ('read', -1, 7.781359713525), ('root', -1, 7.759333407195), ('Path', -1, 7.743391863326), ('rel', -1, 7.731319031025)], [('errors', 0, 5.395585136613), ('error', -1, 10.237079700718), ('errors', 0, 4.338229907216), ('print', 1, 4.169925001442), ('error', 0, 11.559018523347), ('print', 0, 7.222392421336), ('__name__', -1, 9.992018506079), ('exit', -1, 8.846129968915), ('sys', -1, 8.837866809741), ('main', 0, 6.829722735086)]), ((1, ['error']), (3, ['errors', 'root', 'str'])), ([(1, 356, 100.0, 100, 0.0), (100, 355, 2.77, 14, 0.32), (276, 354, 1.20652173913, 6, 0.836956521739)], [(('append', 'warnings'), 8, 6), (('append', 'errors'), 6, 4), (('list', 'str'), 6, 6), (('read', 'root'), 6, 2), (('root', 'REQUIRED'), 5, 5), (('Path', 'tmp'), 3, 3), (('_', 'check'), 3, 3), (('errors', '_'), 3, 1), (('errors', 'print'), 3, 2), (('errors', 'sorted'), 3, 3)]), [(('errors',), 23, 14), (('append',), 16, 4), (('rel',), 16, 13), (('root',), 15, 6), (('str',), 13, 10), (('warnings',), 13, 11), (('REQUIRED',), 11, 11), (('ok',), 9, 6), (('sorted',), 9, 8), (('Path',), 8, 6)], [(1, 6.643856189775, 6.643856189775, 0.0, 0.0), (2, 14.287712379549, 7.143856189775, 7.643856189775, 2.150514997832), (4, 25.253496664212, 6.313374166053, 10.965784284662, 1.767497552677), (8, 56.474219587259, 7.059277448407, 31.220722923048, 2.236293070151), (16, 111.958149299464, 6.997384331216, 55.483929712205, 1.982464744404), (32, 197.415608606565, 6.169237768955, 85.457459307101, 1.763298248871), (64, 399.445950030684, 6.241342969229, 202.030341424119, 2.02337572419), (128, 760.816105903741, 5.943875827373, 361.370155873057, 1.904678482396), (256, 1641.855605239961, 6.413498457969, 881.03949933622, 2.158018991054), (356, 2371.530094313088, 6.66160138852, 729.674489073127, 1.444420621853)], [(6.684308632406, 0.620422860683, 0.719101123596, 0.280898876404, 0.022707243886, 1.003408676467), (6.532525643786, 0.468639872062, 0.219101123596, 1.061797752809, -0.129075744734, 0.980623916502), (6.712704324132, 0.648818552409, 0.005617977528, 2.997191011236, 0.051102935612, 1.007671268908), (6.71832230166, 0.654436529937, 0.0, 3.997191011236, 0.05672091314, 1.008514606298), (8.23304624558, 2.169160473857, 0.058988764045, 2.002808988764, 1.57144485706, 1.235895960357), (6.879063413437, 0.815177641714, 0.058988764045, 2.002808988764, 0.217462024917, 1.032644106459), (6.879063413437, 0.815177641714, 0.058988764045, 2.002808988764, 0.217462024917, 1.032644106459), (6.684308632406, 0.620422860683, 0.0, 2.280898876404, 0.022707243886, 1.003408676467), (6.653117087849, 0.589231316126, 0.058988764045, 2.002808988764, -0.008484300671, 0.998726387219), (6.163329923122, 0.099444151398, 0.070224719101, 1.842696629213, -0.498271465398, 0.925202449631), (6.257546567603, 0.19366079588, 0.067901234568, 1.888888888889, -0.404054820917, 0.939345692221), (5.387466155238, -0.676419616486, 0.143258426966, 1.567415730337, -1.274135233282, 0.808734392983), (5.115952388089, -0.947933383635, 0.258426966292, 1.595505617978, -1.545649000431, 0.767976360295), (6.386964086352, 0.323078314628, 0.095505617978, 1.921348314607, -0.274637302168, 0.958773080803), (6.675880490336, 0.611994718613, 0.061797752809, 2.005617977528, 0.014279101816, 1.002143493881), (6.199844031842, 0.135958260118, 0.058988764045, 2.002808988764, -0.461757356678, 0.930683730571), (6.774112042897, 0.710226271174, 0.058988764045, 2.002808988764, 0.112510654377, 1.016889430606), (6.942500264924, 0.878614493201, 0.058988764045, 2.002808988764, 0.280898876404, 1.042166869499)], 0.5979897507806657, [], [(6.12324929972, -0.5383520888, 0.919185784708, 6.074688480582, 0.010802708859, -0.549154797659, 8), (6.101408450704, -0.560192937816, 0.915907166289, 6.053033618081, -0.010852153643, -0.549340784173, 8)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(-0.061634159174, 0.989835864082, -0.659349775971, 0.901022331191, -0.825236714702), (-5.178731710099, 0.145971427389, -5.776447326895, 0.132874065859, -69.339463700301), (1.857462542883, 1.306315556197, 1.259746926087, 1.189105719874, 24.870077033685), (-1.183196576925, 0.804878155449, -1.780912193722, 0.732660048259, -15.842144503458), (0.048473778839, 1.007993847619, -0.549241837958, 0.9175510803, 0.649028761547), (-6.015411992885, 0.007993847619, -6.613127609681, 0.007276595523, -80.542006203878), (0.458586138389, 1.075625787763, -0.139129478408, 0.979114709768, 6.140135978523), (0.936114228277, 1.154375307108, 0.33839861148, 1.050798387917, 12.533890957192), (-0.0, 1.0, -0.597715616797, 0.910274484777, -0.0), (0.005617977528, 1.000926464933, -0.592097639269, 0.911117822167, 0.075220646808), (0.478011526451, 1.078829243235, -0.119704090345, 0.982030733548, 6.400227843829), (-0.552504742093, 0.908886024095, -1.15022035889, 0.827335757304, -7.397638003508), (0.209358937095, 1.034525541044, -0.388356679702, 0.941702203862, 2.803164410067), (-0.200160245632, 0.96699142214, -0.797875862429, 0.880227618572, -2.68000059922), (0.185427390534, 1.030578971556, -0.412288226263, 0.938109742355, 2.48273834883), (0.105689165948, 1.017429280486, -0.492026450849, 0.926139914091, 1.415101321329), (0.0, 1.0, -0.597715616797, 0.910274484777, 0.0), (0.132422115864, 1.021837831524, -0.465293500933, 0.930152905616, 1.773036142836), (-0.386176480156, 0.936315343875, -0.983892096953, 0.852303967234, -5.170623142241), (0.323094682086, 1.05328178898, -0.274620934711, 0.958775537788, 4.326003592074), (-0.179917979484, 0.970329589597, -0.77763359628, 0.883266267234, -2.408971328464), (0.068375938267, 1.011275927819, -0.52933967853, 0.920538674163, 0.915504249847), (-0.03606102124, 0.994053149647, -0.633776638036, 0.904861218636, -0.482830934911), (-0.165055669796, 0.972780544356, -0.762771286592, 0.885497308814, -2.209975774957), (0.194371837518, 1.03205400709, -0.403343779279, 0.939452429565, 2.602498010404), (0.20059945091, 1.033081007536, -0.397116165887, 0.940387281867, 2.685881239524), (0.182542676731, 1.030103251216, -0.415172940066, 0.937676706267, 2.444114122042), (0.286619376895, 1.047266618747, -0.311096239901, 0.953300081804, 3.837625695358), (0.23295597089, 1.038416945777, -0.364759645906, 0.945244450301, 3.119111587846), (0.300947414782, 1.049629466338, -0.296768202014, 0.955450921677, 4.029467736727), (-5.989199129604, 0.012316630776, -6.586914746401, 0.011211514734, -80.191034965426), (0.283846761709, 1.046809384674, -0.313868855088, 0.952883873294, 3.80050238779), (-6.032763373653, 0.005132418261, -6.63047899045, 0.004671909389, -80.774328614906), (-4.652313128904, 0.232783514723, -5.250028745701, 0.211896893929, -62.291100482196), (-0.529216437397, 0.912726516079, -1.126932054193, 0.830831659166, -7.085824484574), (-5.970677946048, 0.015370973198, -6.568393562844, 0.013991804709, -79.94304974302)], [(55.363120125424, 1.827578215845, 21.023270464622, 1.20766267327), (53.768917226873, 1.803747774434, 19.429067566071, 1.191915530778), (64.253372458864, 1.960471361098, 29.913522798062, 1.295478390083), (114.682513718101, 2.71429554325, 80.342664057299, 1.793604992326), (80.511444023072, 2.203500038451, 46.17159436227, 1.456071605535), (54.102250560206, 1.808730503093, 19.762400899405, 1.195208115117), (54.102250560206, 1.808730503093, 19.762400899405, 1.195208115117), (65.012362919757, 1.971816891662, 30.672513258955, 1.302975510398), (74.026225872756, 2.106557791445, 39.686376211954, 1.392012222381), (48.870747454563, 1.730529021736, 14.530897793762, 1.143532619529), (42.978793770083, 1.642455002298, 8.638944109281, 1.085333356243), (-50.046486925309, 0.251895805996, -84.386336586111, 0.166452609151), (-61.597760039762, 0.079225227222, -95.937609700564, 0.052351986289), (-66.616850563389, 0.004198928645, -100.956700224191, 0.002774649724)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.127649889145, 8.475733430966), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.178271038131, 7.475733430966), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.140419050856, 6.890770930245), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.133497954969, 6.475733430966), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.093349362827, 6.153805336079), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.014537708119, 5.890770930245), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.038955386606, 5.668378508909), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.038929887674, 5.475733430966), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.042101793529, 5.305808429524), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.192287928144, 4.57705291574)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, 6.325378862681, 0.059908607, 0.014253212128, 6.65548088285, -0.00612050567, 0.999081226073, 6.063201619417, -0.000684152306, 0.059154929577, -6.602446458942, 2.002816901408, -0.00612050567, 6.644210642649, -0.017390745871, 0.997389404611, 6.042198655586, -0.021687116137, 0.05698005698, -6.60462133154, 2.008547008547, -0.017390745871), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, 5.170465158461, 0.050434116514, 0.011999079885, 6.665044021886, 0.003442633366, 1.000516787656, 6.062174780046, -0.001710991677, 0.059154929577, -6.602446458942, 2.002816901408, 0.003442633366, 6.642537249173, -0.019064139347, 0.99713820473, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 2.0, -0.019064139347), ('Path', 8, 0.022471910112, 5.475733430966, 5.454531364774, 0.085291891892, 0.020292300035, 6.65808776276, -0.00351362576, 0.999472555388, 6.065282957646, 0.001397185922, 0.059154929577, -6.602446458942, 2.002816901408, -0.00351362576, 6.660356894226, -0.001244494294, 0.999813183915, 6.044616580071, -0.019269191652, 0.060344827586, -6.601256560934, 2.008620689655, -0.001244494294), ('REQUIRED', 11, 0.030898876404, 5.016301812329, 4.448325928148, 0.107436488872, 0.025560852487, 6.65975119897, -0.00185018955, 0.999722260543, 6.066651834577, 0.002766062854, 0.059154929577, -6.602446458942, 2.002816901408, -0.00185018955, 6.684490941487, 0.022889552967, 1.003436043623, 6.052006120113, -0.01187965161, 0.049275362319, -6.612326026201, 2.023188405797, 0.022889552967), ('_', 3, 0.008426966292, 6.890770930245, 6.248419141701, 0.040249874513, 0.009576086447, 6.677852787145, 0.016251398625, 1.002439563354, 6.060793864566, -0.003091907158, 0.056338028169, -6.605263360351, 2.008450704225, 0.016251398625, 6.667084677415, 0.005483288895, 1.000823118733, 6.044649361406, -0.019236410317, 0.053824362606, -6.607777025914, 2.008498583569, 0.005483288895), ('append', 16, 0.044943820225, 4.475733430966, 5.404198846919, 0.139431101511, 0.033172880603, 6.667743142766, 0.006141754246, 1.000921963637, 6.0682354239, 0.004349652177, 0.059154929577, -6.602446458942, 2.005633802817, 0.006141754246, 6.777161857344, 0.115560468824, 1.017347250621, 6.072279857636, 0.008394085913, 0.041176470588, -6.620424917932, 2.055882352941, 0.115560468824), ('args', 4, 0.011235955056, 6.475733430966, 8.863543605793, 0.050434116514, 0.011999079885, 6.655595599155, -0.006005789365, 0.999098446602, 6.062174780046, -0.001710991677, 0.059154929577, -6.602446458942, 2.002816901408, -0.006005789365, 6.642070680529, -0.019530707991, 0.997068166218, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 2.002840909091, -0.019530707991), ('artifacts', 4, 0.011235955056, 6.475733430966, 9.026002895728, 0.050434116514, 0.011999079885, 6.650449034737, -0.011152353783, 0.998325874946, 6.062174780046, -0.001710991677, 0.061971830986, -6.599629557534, 1.997183098592, -0.011152353783, 6.636384016328, -0.025217372191, 0.996214517993, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 1.997159090909, -0.025217372191), ('base', 5, 0.01404494382, 6.153805336079, 6.796608011763, 0.059908607, 0.014253212128, 6.657840198647, -0.003761189873, 0.999435392535, 6.063201619417, -0.000684152306, 0.059154929577, -6.602446458942, 2.002816901408, -0.003761189873, 6.648524801807, -0.013076586713, 0.998037020538, 6.042198655586, -0.021687116137, 0.05698005698, -6.60462133154, 2.005698005698, -0.013076586713), ('bool', 3, 0.008426966292, 6.890770930245, 7.993847066189, 0.040249874513, 0.009576086447, 6.652706742674, -0.008894645845, 0.998664788641, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.008894645845, 6.63557603019, -0.02602535833, 0.996093227917, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 2.0, -0.02602535833), ('check', 5, 0.01404494382, 6.153805336079, 5.309196791166, 0.059908607, 0.014253212128, 6.657954419436, -0.003646969084, 0.999452538681, 6.063201619417, -0.000684152306, 0.059154929577, -6.602446458942, 2.005633802817, -0.003646969084, 6.674987832692, 0.013386444172, 1.002009493422, 6.042198655586, -0.021687116137, 0.054131054131, -6.607470334389, 2.014245014245, 0.013386444172), ('documented', 3, 0.008426966292, 6.890770930245, 8.864386190049, 0.040249874513, 0.009576086447, 6.657466864477, -0.004134524043, 0.999379349829, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.004134524043, 6.639208304487, -0.022393084033, 0.996638483343, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 2.0, -0.022393084033), ('dst', 3, 0.008426966292, 6.890770930245, 9.475229907372, 0.040249874513, 0.009576086447, 6.65616418811, -0.00543720041, 0.999183799796, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.00543720041, 6.636695543156, -0.024905845364, 0.996261282549, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 1.99716713881, -0.024905845364), ('errors', 23, 0.064606741573, 3.952171474909, 3.976399365648, 0.176986066975, 0.04210780525, 6.672963872216, 0.011362483696, 1.001705668507, 6.069750320557, 0.005864548834, 0.059154929577, -6.602446458942, 2.005633802817, 0.011362483696, 6.777579072067, 0.115977683547, 1.017409880415, 6.113384848449, 0.049499076726, 0.051051051051, -6.610550337469, 2.051051051051, 0.115977683547), ('failures', 5, 0.01404494382, 6.153805336079, 8.066567827038, 0.059908607, 0.014253212128, 6.653838641889, -0.007762746631, 0.998834702622, 6.063201619417, -0.000684152306, 0.059154929577, -6.602446458942, 2.002816901408, -0.007762746631, 6.669468296438, 0.007866907918, 1.001180933451, 6.042198655586, -0.021687116137, 0.05698005698, -6.60462133154, 2.011396011396, 0.007866907918), ('findall', 3, 0.008426966292, 6.890770930245, 3.299556696268, 0.040249874513, 0.009576086447, 6.694016338725, 0.032414950205, 1.004865939631, 6.060793864566, -0.003091907158, 0.056338028169, -6.605263360351, 2.011267605634, 0.032414950205, 6.676017063515, 0.014415674995, 1.002163995435, 6.044649361406, -0.019236410317, 0.053824362606, -6.607777025914, 2.011331444759, 0.014415674995), ('list', 7, 0.019662921348, 5.668378508909, 5.633545762227, 0.077256022676, 0.018380438714, 6.662018178731, 0.000416790211, 1.000062566069, 6.064700405264, 0.000814633541, 0.059154929577, -6.602446458942, 2.002816901408, 0.000416790211, 6.654147593961, -0.007453794559, 0.99888108067, 6.043168377395, -0.020717394328, 0.063037249284, -6.598564139236, 2.005730659026, -0.007453794559), ('main', 5, 0.01404494382, 6.153805336079, 8.207355344844, 0.059908607, 0.014253212128, 6.660918106007, -0.000683282513, 0.999897429691, 6.063201619417, -0.000684152306, 0.059154929577, -6.602446458942, 2.002816901408, -0.000683282513, 6.621613078396, -0.039988310124, 0.993997192598, 6.042198655586, -0.021687116137, 0.062678062678, -6.598923325842, 1.994301994302, -0.039988310124), ('missing', 4, 0.011235955056, 6.475733430966, 9.506815286308, 0.050434116514, 0.011999079885, 6.657524591752, -0.004076796768, 0.999388015504, 6.062174780046, -0.001710991677, 0.059154929577, -6.602446458942, 2.002816901408, -0.004076796768, 6.632679216748, -0.028922171772, 0.995658375504, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 2.0, -0.028922171772), ('name', 4, 0.011235955056, 6.475733430966, 8.761726235926, 0.050434116514, 0.011999079885, 6.65724887071, -0.00435251781, 0.9993466259, 6.062174780046, -0.001710991677, 0.059154929577, -6.602446458942, 2.002816901408, -0.00435251781, 6.621149876025, -0.040451512494, 0.993927659412, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 1.997159090909, -0.040451512494), ('needle', 3, 0.008426966292, 6.890770930245, 9.279006200697, 0.040249874513, 0.009576086447, 6.655833363812, -0.005768024708, 0.999134138419, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.005768024708, 6.621567188099, -0.040034200421, 0.993990303819, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 1.99716713881, -0.040034200421), ('ok', 9, 0.025280898876, 5.305808429524, 5.771361118177, 0.092975717364, 0.022120404542, 6.661982609041, 0.000381220521, 1.000057226558, 6.065792280089, 0.001906508366, 0.059154929577, -6.602446458942, 2.005633802817, 0.000381220521, 6.694106077036, 0.032504688516, 1.004879410613, 6.046606141692, -0.017279630031, 0.051873198847, -6.609728189673, 2.025936599424, 0.032504688516), ('parser', 4, 0.011235955056, 6.475733430966, 6.671940006815, 0.050434116514, 0.011999079885, 6.65453579955, -0.00706558897, 0.998939355786, 6.062174780046, -0.001710991677, 0.059154929577, -6.602446458942, 2.002816901408, -0.00706558897, 6.651027137903, -0.010574250617, 0.998412656357, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 2.002840909091, -0.010574250617), ('path', 8, 0.022471910112, 5.475733430966, 6.085893658539, 0.085291891892, 0.020292300035, 6.6588201244, -0.00278126412, 0.999582493164, 6.065282957646, 0.001397185922, 0.059154929577, -6.602446458942, 2.002816901408, -0.00278126412, 6.661745868156, 0.000144479636, 1.000021688424, 6.044616580071, -0.019269191652, 0.057471264368, -6.604130124152, 2.008620689655, 0.000144479636), ('print', 7, 0.019662921348, 5.668378508909, 7.564150190746, 0.077256022676, 0.018380438714, 6.682256942463, 0.020655553943, 1.003100688969, 6.064700405264, 0.000814633541, 0.056338028169, -6.605263360351, 2.011267605634, 0.020655553943, 6.638418508542, -0.023182879978, 0.99651992387, 6.043168377395, -0.020717394328, 0.057306590258, -6.604294798262, 2.005730659026, -0.023182879978), ('published', 3, 0.008426966292, 6.890770930245, 8.544287233569, 0.040249874513, 0.009576086447, 6.658010757326, -0.003590631194, 0.99946099579, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.003590631194, 6.639962162341, -0.021639226179, 0.996751648002, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 2.0, -0.021639226179), ('rcl_hits', 4, 0.011235955056, 6.475733430966, 9.698969431753, 0.050434116514, 0.011999079885, 6.647557890359, -0.014043498161, 0.997891873539, 6.062174780046, -0.001710991677, 0.064788732394, -6.596812656126, 1.994366197183, -0.014043498161, 6.621421902132, -0.040179486388, 0.993968494354, 6.042903872357, -0.020981899366, 0.068181818182, -6.593419570338, 1.988636363636, -0.040179486388), ('re', 5, 0.01404494382, 6.153805336079, 3.327789477878, 0.059908607, 0.014253212128, 6.678980577005, 0.017379188485, 1.002608860463, 6.063201619417, -0.000684152306, 0.056338028169, -6.605263360351, 2.008450704225, 0.017379188485, 6.684651065643, 0.023049677123, 1.003460080509, 6.042198655586, -0.021687116137, 0.054131054131, -6.607470334389, 2.014245014245, 0.023049677123), ('read', 6, 0.016853932584, 5.890770930245, 5.746102051267, 0.068817493173, 0.016372778094, 6.663696322349, 0.002094933829, 1.000314479013, 6.064019912531, 0.000134140808, 0.059154929577, -6.602446458942, 2.005633802817, 0.002094933829, 6.707351323732, 0.045749935212, 1.00686770831, 6.042331135586, -0.021554636137, 0.048571428571, -6.613029959948, 2.025714285714, 0.045749935212), ('read_text', 3, 0.008426966292, 6.890770930245, 8.305649590011, 0.040249874513, 0.009576086447, 6.654638706414, -0.006962682106, 0.998954803553, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.006962682106, 6.635199321324, -0.026402067196, 0.996036678622, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 2.0, -0.026402067196), ('rel', 16, 0.044943820225, 4.475733430966, 5.488383029594, 0.139431101511, 0.033172880603, 6.667062417905, 0.005461029385, 1.000819777268, 6.0682354239, 0.004349652177, 0.059154929577, -6.602446458942, 2.005633802817, 0.005461029385, 6.665292799899, 0.003691411379, 1.000554132732, 6.072279857636, 0.008394085913, 0.061764705882, -6.599836682638, 2.011764705882, 0.003691411379), ('replace', 3, 0.008426966292, 6.890770930245, 9.538360258884, 0.040249874513, 0.009576086447, 6.6558823281, -0.005719060419, 0.999141488647, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.005719060419, 6.636880042825, -0.024721345695, 0.996288978542, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 2.0, -0.024721345695), ('root', 15, 0.042134831461, 4.568842835358, 3.129518879713, 0.133435977377, 0.031746545051, 6.68289073025, 0.02128934173, 1.003195829424, 6.067964294208, 0.004078522485, 0.059154929577, -6.602446458942, 2.008450704225, 0.02128934173, 6.745166845131, 0.083565456611, 1.012544349585, 6.067544621821, 0.003658850097, 0.049853372434, -6.611748016086, 2.043988269795, 0.083565456611), ('s', 5, 0.01404494382, 6.153805336079, 6.243268330689, 0.059908607, 0.014253212128, 6.668481365311, 0.006879976791, 1.001032781217, 6.063201619417, -0.000684152306, 0.059154929577, -6.602446458942, 2.005633802817, 0.006879976791, 6.642080176227, -0.019521212293, 0.997069591656, 6.042198655586, -0.021687116137, 0.059829059829, -6.601772328691, 2.002849002849, -0.019521212293), ('sdf', 4, 0.011235955056, 6.475733430966, 6.815797197415, 0.050434116514, 0.011999079885, 6.657295547918, -0.004305840602, 0.999353632805, 6.062174780046, -0.001710991677, 0.059154929577, -6.602446458942, 2.002816901408, -0.004305840602, 6.649105690316, -0.012495698204, 0.998124220067, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 2.002840909091, -0.012495698204), ('self_test', 3, 0.008426966292, 6.890770930245, 9.845015265737, 0.040249874513, 0.009576086447, 6.663581064448, 0.001979675928, 1.000297177182, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.005633802817, 0.001979675928, 6.644412943902, -0.017188444618, 0.997419772872, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 2.00283286119, -0.017188444618), ('set', 3, 0.008426966292, 6.890770930245, 7.378015630567, 0.040249874513, 0.009576086447, 6.678501915029, 0.016900526509, 1.002537006573, 6.060793864566, -0.003091907158, 0.056338028169, -6.605263360351, 2.008450704225, 0.016900526509, 6.676017063515, 0.014415674995, 1.002163995435, 6.044649361406, -0.019236410317, 0.053824362606, -6.607777025914, 2.011331444759, 0.014415674995), ('shutil', 3, 0.008426966292, 6.890770930245, 6.053170181718, 0.040249874513, 0.009576086447, 6.653016942459, -0.008584446061, 0.998711353988, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.008584446061, 6.6578759588, -0.00372542972, 0.999440760637, 6.044649361406, -0.019236410317, 0.056657223796, -6.604944164724, 2.00566572238, -0.00372542972), ('sorted', 9, 0.025280898876, 5.305808429524, 5.322602257133, 0.092975717364, 0.022120404542, 6.675281315147, 0.013679926627, 1.002053549264, 6.065792280089, 0.001906508366, 0.056338028169, -6.605263360351, 2.008450704225, 0.013679926627, 6.612927580988, -0.048673807532, 0.992693377359, 6.046606141692, -0.017279630031, 0.060518731988, -6.601082656531, 1.99711815562, -0.048673807532), ('str', 13, 0.036516853933, 4.775293712825, 3.245262117581, 0.120870106332, 0.028756924118, 6.665202271797, 0.003600883277, 1.000540543192, 6.067360847171, 0.003475075448, 0.059154929577, -6.602446458942, 2.005633802817, 0.003600883277, 6.678735717113, 0.017134328593, 1.002572103552, 6.05905587301, -0.004829898713, 0.064139941691, -6.597461446829, 2.020408163265, 0.017134328593), ('subscribed', 3, 0.008426966292, 6.890770930245, 7.311663635875, 0.040249874513, 0.009576086447, 6.658333352133, -0.003268036387, 0.999509421805, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.003268036387, 6.64045706437, -0.02114432415, 0.996825939753, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 2.0, -0.02114432415), ('target', 3, 0.008426966292, 6.890770930245, 8.866061308102, 0.040249874513, 0.009576086447, 6.65594423065, -0.00565715787, 0.99915078109, 6.060793864566, -0.003091907158, 0.059154929577, -6.602446458942, 2.002816901408, -0.00565715787, 6.636930114405, -0.024671274115, 0.99629649499, 6.044649361406, -0.019236410317, 0.059490084986, -6.602111303534, 2.0, -0.024671274115), ('tmp', 4, 0.011235955056, 6.475733430966, 5.784934377107, 0.050434116514, 0.011999079885, 6.6534199317, -0.00818145682, 0.998771848337, 6.062174780046, -0.001710991677, 0.059154929577, -6.602446458942, 2.002816901408, -0.00818145682, 6.652911859048, -0.008689529472, 0.998695579491, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 2.002840909091, -0.008689529472), ('warnings', 13, 0.036516853933, 4.775293712825, 4.01656438451, 0.120870106332, 0.028756924118, 6.652799537567, -0.008801850953, 0.998678718458, 6.067360847171, 0.003475075448, 0.064788732394, -6.596812656126, 1.994366197183, -0.008801850953, 6.686787568016, 0.025186179496, 1.003780799545, 6.05905587301, -0.004829898713, 0.055393586006, -6.606207802514, 2.01749271137, 0.025186179496), ('work', 4, 0.011235955056, 6.475733430966, 8.848410239388, 0.050434116514, 0.011999079885, 6.657603521207, -0.003997867313, 0.999399863925, 6.062174780046, -0.001710991677, 0.059154929577, -6.602446458942, 2.002816901408, -0.003997867313, 6.632845146995, -0.028756241525, 0.995683283966, 6.042903872357, -0.020981899366, 0.059659090909, -6.601942297611, 2.0, -0.028756241525)], (45, (-0.002583148629, -0.013076586713, -0.048673807532, 0.115977683547), (0.000449167213, -0.003590631194, -0.014043498161, 0.032414950205)), ((0, 25, 4, 4, 10, 2), ([], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'args', 'artifacts', 'base', 'bool', 'documented', 'dst', 'main', 'missing', 'name', 'needle', 'parser', 'print', 'published', 'rcl_hits', 'read_text', 'replace', 's', 'sdf', 'self_test', 'sorted', 'subscribed', 'target', 'work'], ['Path', 'list', 'shutil', 'tmp'], ['_', 'failures', 'path', 'rel'], ['REQUIRED', 'check', 'findall', 'ok', 're', 'read', 'root', 'set', 'str', 'warnings'], ['append', 'errors']), [('errors', 23, 0.115977683547, 0.011362483696), ('append', 16, 0.115560468824, 0.006141754246), ('rel', 16, 0.003691411379, 0.005461029385), ('root', 15, 0.083565456611, 0.02128934173), ('str', 13, 0.017134328593, 0.003600883277), ('warnings', 13, 0.025186179496, -0.008801850953), ('REQUIRED', 11, 0.022889552967, -0.00185018955), ('ok', 9, 0.032504688516, 0.000381220521), ('sorted', 9, -0.048673807532, 0.013679926627), ('Path', 8, -0.001244494294, -0.00351362576)], [('_', 3, 0.005483288895, 0.016251398625), ('bool', 3, -0.02602535833, -0.008894645845), ('documented', 3, -0.022393084033, -0.004134524043), ('dst', 3, -0.024905845364, -0.00543720041), ('findall', 3, 0.014415674995, 0.032414950205), ('needle', 3, -0.040034200421, -0.005768024708), ('published', 3, -0.021639226179, -0.003590631194), ('read_text', 3, -0.026402067196, -0.006962682106), ('replace', 3, -0.024721345695, -0.005719060419), ('self_test', 3, -0.017188444618, 0.001979675928)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-ppm inventory")
 if any("identifier-ppm" in t for t in md_texts): p.append("md identifier-ppm anchor divergence")
 return p
def repo_md_texts():
 out=[]
 for dirpath,dirnames,filenames in os.walk(ROOT):
  dirnames[:]=[d for d in dirnames if d!=".git"]
  for f in filenames:
   if f.endswith(".md"):
    with open(os.path.join(dirpath,f),errors="ignore") as fh: out.append(fh.read())
 return out
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),repo_md_texts()),[])
 def test_mutations(self):
  src=open(SRC).read()
  self.assertTrue(problems(src+"\nzz=1\n",[]))
  self.assertTrue(problems(src,["identifier-ppm"]))
if __name__=="__main__": unittest.main()
