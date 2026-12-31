import ast,collections,math,os,unittest
# Distinct case-sensitively; PPM prediction-by-partial-matching profile.
# PPM-B convention: symbol (c-1/2)/T, escape D/(2T); these already sum to 1
# over seen symbols plus escape, so renormalization factor is 1.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 4856.769123149543, 6.76430239993, 0.019218597424, 1.002849274818, 0.997158820483, 106, 0.147632311978, 104, 0.144846796657, 335, 0.466573816156, 173, 0.240947075209, 612, 508, 173, 1.800835654596, 6.76430239993, 7.838916701395, 3.647785939842, 0.082462160192, 13.330183753702, 0.12590614214, 0.004367914618, 9.7099019e-05, 0.944444444444, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883), [(-887.230876850457, 0.845537799991, 887.230876850457), (-887.230876850457, 0.845537799991, 887.230876850457), (-13.230876850457, 0.997283187505, 13.230876850457), (13.798952950146, 1.002849274818, -13.798952950146), (11.798952950146, 1.0024352994, -11.798952950146), (-1407.230876850457, 0.775346284028, 1407.230876850457), (380.211763674269, 1.08493396446, -380.211763674269)], [(0, 52), (1, 75), (2, 33), (3, 30), (4, 25), (5, 34), (6, 54), (7, 64), (8, 86), (9, 129), (10, 86), (11, 37), (12, 9), (13, 4)], ([('PASS', -1, 7.434628227637), ('WARN', -1, 8.434628227637), ('FAIL', -1, 8.434628227637), ('REQUIRED_FILES', -1, 8.434628227637), ('REQUIRED_MODULES', -1, 8.434628227637), ('TOOLS', -1, 8.434628227637), ('COLOUR_GROUPS', -1, 8.434628227637), ('COLOUR_MIN_COUNT', -1, 8.434628227637), ('dataclass', -1, 8.434628227637), ('Check', -1, 8.434628227637)], [('print', 0, 8.781359713525), ('render_text', 0, 10.78299820892), ('root', 1, 1.0), ('checks', 1, 6.169925001442), ('strict', 0, 10.998120266782), ('args', 1, 2.584962500721), ('failed', 0, 9.928666412305), ('__name__', 0, 11.377752795022), ('SystemExit', -1, 10.802779339285), ('main', 0, 9.797661525854)]), ((1, ['setdefault']), (1, ['Check'])), ([(1, 718, 173.0, 173, 0.0), (173, 717, 2.93063583815, 18, 0.242774566474), (506, 716, 1.205533596838, 7, 0.788537549407)], [(('checks', 'Check'), 21, 7), (('append', 'checks'), 18, 1), (('list', 'Check'), 7, 2), (('Check', 'checks'), 6, 6), (('g', 'b'), 6, 5), (('r', 'g'), 6, 1), (('Check', 'FAIL'), 5, 4), (('add_argument', 'parser'), 5, 2), (('root', 'Path'), 5, 4), (('Check', 'PASS'), 4, 4)]), [(('checks',), 43, 18), (('Check',), 33, 10), (('root',), 23, 14), (('append',), 22, 3), (('str',), 21, 16), (('FAIL',), 19, 13), (('WARN',), 14, 10), (('PASS',), 13, 10), (('group',), 13, 9), (('Path',), 12, 10)], [(1, 7.434628227637, 7.434628227637, 0.0, 0.0), (2, 15.869256455273, 7.934628227637, 8.434628227637, 2.134505716948), (4, 32.738512910547, 8.184628227637, 16.869256455273, 2.063014924664), (8, 66.477025821094, 8.309628227637, 33.738512910547, 2.030545064852), (16, 126.697663684205, 7.918603980263, 60.220637863111, 1.905886464072), (32, 242.819337853514, 7.588104307922, 116.121674169308, 1.916525773188), (64, 393.281153404429, 6.145018021944, 150.461815550915, 1.619645110974), (128, 834.348631479367, 6.518348683433, 441.067478074938, 2.121506775132), (256, 1648.587050677269, 6.439793166708, 814.238419197902, 1.975897111204), (718, 4856.769123149543, 6.76430239993, 3208.182072472274, 2.946019211515)], [(7.356267862688, 0.611184060182, 0.759052924791, 0.240947075209, 0.591965462759, 1.087513157715), (6.737075676769, -0.008008125737, 0.292479108635, 0.948467966574, -0.02722672316, 0.995974939979), (6.833231900696, 0.08814809819, 0.08635097493, 2.714484679666, 0.068929500766, 1.01019018617), (6.859739451501, 0.114655648995, 0.054317548747, 3.660167130919, 0.095437051571, 1.014108927415), (8.340079266716, 1.59499546421, 0.147632311978, 1.800835654596, 1.575776866786, 1.232954822777), (6.9679591201, 0.222875317594, 0.147632311978, 1.800835654596, 0.203656720171, 1.030107571798), (6.9679591201, 0.222875317594, 0.147632311978, 1.800835654596, 0.203656720171, 1.030107571798), (7.356267862688, 0.611184060182, 0.0, 2.240947075209, 0.591965462759, 1.087513157715), (6.743023001007, -0.002060801499, 0.147632311978, 1.800835654596, -0.021279398922, 0.99685416209), (6.43101544066, -0.314068361846, 0.151810584958, 1.718662952646, -0.33328695927, 0.950728554171), (6.454724093268, -0.290359709239, 0.158050221566, 1.719350073855, -0.309578306662, 0.954233520567), (5.489427119704, -1.255656682802, 0.218662952646, 1.440111420613, -1.274875280225, 0.811528934567), (4.985655666951, -1.759428135555, 0.353760445682, 1.408077994429, -1.778646732979, 0.737053929907), (6.361223358952, -0.383860443554, 0.183844011142, 1.697771587744, -0.403079040978, 0.94041084843), (6.769937692157, 0.02485388965, 0.147632311978, 1.795264623955, 0.005635292227, 1.000833092889), (6.263836959007, -0.481246843499, 0.147632311978, 1.800835654596, -0.500465440922, 0.926013739284), (6.838234301415, 0.093150498909, 0.147632311978, 1.800835654596, 0.073931901485, 1.010929715603), (7.005249475139, 0.260165672633, 0.147632311978, 1.800835654596, 0.240947075209, 1.035620387878)], 0.6107434329284556, [], [(6.78859527121, 0.02429287128, 1.003591334308, 6.750906410946, 0.00582260844, 0.01847026284, 9), (6.776847977685, 0.012545577755, 1.001854674291, 6.739247754887, -0.005836047619, 0.018381625375, 9)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(-0.510324248919, 0.924341303405, -0.529542846343, 0.921715083828, -8.781500083184), (-5.945361966623, 0.118563661965, -5.964580564047, 0.118226801317, -102.305929445858), (1.979150180781, 1.293421140305, 1.959931583357, 1.289746298654, 34.056597376985), (-1.472593310173, 0.781679019373, -1.491811907596, 0.779458128955, -25.339925161621), (0.037646002508, 1.005581250524, 0.018427405084, 1.002724213673, 0.647800638229), (-6.707437799998, 0.005581250524, -6.726656397422, 0.005565393189, -115.419492064818), (0.491684999722, 1.072895313701, 0.472466402299, 1.069847025512, 8.460761711998), (1.254916197494, 1.186049014992, 1.23569760007, 1.182679236825, 21.594205480175), (0.0, 1.0, -0.019218597424, 0.997158820483, 0.0), (0.00278551532, 1.000412969713, -0.016433082103, 0.997570616875, 0.047932276526), (0.435776669888, 1.06460656126, 0.416558072465, 1.061581822904, 7.498708656262), (-0.424755749412, 0.937027357725, -0.443974346836, 0.934365094789, -7.30906410325), (0.117028987895, 1.017350264477, 0.097810390472, 1.014459789745, 2.013798225568), (-0.149010983907, 0.977908208664, -0.168229581331, 0.975129795893, -2.564134411302), (0.152263316386, 1.022573969552, 0.133044718962, 1.019668653336, 2.620099531505), (0.121880812774, 1.018069577242, 0.10266221535, 1.015177058813, 2.097286910775), (0.0, 1.0, -0.019218597424, 0.997158820483, 0.0), (0.118854667432, 1.017620932654, 0.099636070008, 1.014729688905, 2.045213948088), (-0.288570643003, 0.957217634139, -0.307789240427, 0.954498007004, -4.965633380939), (0.228275469108, 1.03384323691, 0.209056871684, 1.030905902682, 3.928092884478), (-0.15750412887, 0.976649047887, -0.176722726294, 0.973874212617, -2.71028179379), (0.092653593457, 1.013736462907, 0.073434996033, 1.010856255633, 1.594354060915), (-0.014538473218, 0.99784458227, -0.033757070642, 0.995009526682, -0.250173500568), (-0.146929002471, 0.978216875168, -0.166147599895, 0.97543758542, -2.528308325846), (0.212411400053, 1.031491291476, 0.193192802629, 1.028560639547, 3.655108945308), (0.172801912976, 1.025618942334, 0.153583315552, 1.022704974803, 2.973521278643), (0.158849406816, 1.023550397811, 0.139630809392, 1.020642307386, 2.733430915973), (0.19707867481, 1.029218121017, 0.177860077387, 1.026293927573, 3.391268204292), (0.170808028319, 1.025323336718, 0.151589430895, 1.022410209055, 2.939211135014), (0.290845648221, 1.043119649323, 0.271627050798, 1.040155959142, 5.004780959279), (-6.686970240576, 0.008615691611, -6.706188838, 0.008591212884, -115.067292703047), (0.232103237456, 1.03441072702, 0.212884640033, 1.031471780451, 3.99395992518), (-6.722930859202, 0.003284309573, -6.742149456626, 0.00327497826, -115.686091782503), (-5.324541704921, 0.210604069449, -5.343760302344, 0.210005705481, -91.623048529806), (-0.719959631908, 0.893261573468, -0.739178229331, 0.890723656982, -12.388840194979), (-6.658682846018, 0.012809471167, -6.677901443442, 0.01277307716, -114.580532063726)], [(82.884477207213, 1.772681749895, 81.445958225828, 1.749223886749), (82.131415982723, 1.765661416482, 80.692897001338, 1.742296453272), (83.17769237595, 1.775415217214, 81.739173394566, 1.751921182147), (200.55717355848, 2.869672983902, 199.118654577096, 2.831698657074), (144.275553475717, 2.344993548647, 142.837034494333, 2.31396229459), (66.731415982723, 1.622096549461, 65.292897001338, 1.600631377346), (66.731415982723, 1.622096549461, 65.292897001338, 1.600631377346), (106.674312918656, 1.994459970698, 105.235793937272, 1.968067320666), (98.764746985081, 1.920723880994, 97.326228003697, 1.895306979204), (89.051457875514, 1.830172773243, 87.61293889413, 1.805954132502), (76.208520857169, 1.710445854724, 74.770001875785, 1.687811557969), (-81.114733810244, 0.243816495264, -82.553252791628, 0.240590076321), (-100.81228135932, 0.060188196918, -102.250800340705, 0.059391727678), (-107.027636942068, 0.002246203559, -108.466155923453, 0.002216479591)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.088147223883, 9.487840033823), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.188747188776, 8.487840033823), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.131444586946, 7.902877533102), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.116903387339, 7.487840033823), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.061383007275, 7.165911938936), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.036485200582, 6.902877533102), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.049938818671, 6.680485111765), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.029355046193, 6.487840033823), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.008337778686, 6.317915032381), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.065659488385, 6.165911938936), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.223598273264, 5.316421763366)], [('Check', 33, 0.045961002786, 4.443445914465, 1.885843768581, 0.14155814241, 0.030277641617, 6.765621436886, 0.001319036956, 1.000194999703, 6.748264499571, 0.003180697065, 0.147838214784, -6.616464185146, 1.801952580195, 0.001319036956, 6.950939297213, 0.186636897284, 1.027591447905, 6.788085771794, 0.043001969288, 0.116788321168, -6.647514078762, 1.865693430657, 0.186636897284), ('FAIL', 19, 0.026462395543, 5.239912520379, 5.224120179847, 0.096112230094, 0.020557289099, 6.770496351045, 0.006193951115, 1.000915682172, 6.747130562041, 0.002046759535, 0.146443514644, -6.617858885285, 1.803347280335, 0.006193951115, 6.787844867206, 0.023542467276, 1.003480398404, 6.747305510425, 0.002221707919, 0.141630901288, -6.622671498642, 1.818311874106, 0.023542467276), ('Optional', 3, 0.004178272981, 7.902877533102, 8.379547103536, 0.022887983066, 0.004895473597, 6.761943672458, -0.002358727471, 0.999651297749, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.002358727471, 6.749287501332, -0.015014898598, 0.997780273898, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.015014898598), ('PASS', 13, 0.018105849582, 5.787400315682, 6.518693731235, 0.072631981547, 0.015535136798, 6.772229745721, 0.007927345791, 1.001171938409, 6.746341431773, 0.001257629266, 0.146443514644, -6.617858885285, 1.803347280335, 0.007927345791, 6.749579370825, -0.014723029105, 0.997823422397, 6.736382627783, -0.008701174723, 0.148936170213, -6.615366229717, 1.801418439716, -0.014723029105), ('Path', 12, 0.016713091922, 5.902877533102, 4.620718978219, 0.068382667174, 0.014626257835, 6.763270633773, -0.001031766157, 0.999847468949, 6.746173559913, 0.001089757407, 0.147838214784, -6.616464185146, 1.800557880056, -0.001031766157, 6.753447002442, -0.010855397488, 0.998395193348, 6.735083262681, -0.010000539825, 0.151558073654, -6.612744326275, 1.800283286119, -0.010855397488), ('WARN', 14, 0.019498607242, 5.680485111765, 5.62550740139, 0.076774054808, 0.016421078134, 6.772843678851, 0.008541278921, 1.001262699155, 6.746496363775, 0.001412561269, 0.146443514644, -6.617858885285, 1.804741980474, 0.008541278921, 6.771832273208, 0.007529873279, 1.001113178098, 6.737846384011, -0.007237418495, 0.143465909091, -6.620836490839, 1.808238636364, 0.007529873279), ('action', 4, 0.005571030641, 7.487840033823, 4.021454265911, 0.028914625114, 0.006184502296, 6.787028051652, 0.022725651722, 1.003359644554, 6.74377371374, -0.001310088766, 0.143654114365, -6.620648285564, 1.807531380753, 0.022725651722, 6.783309790692, 0.019007390762, 1.0028099558, 6.732862933377, -0.012220869129, 0.144257703081, -6.620044696848, 1.806722689076, 0.019007390762), ('add_argument', 5, 0.006963788301, 7.165911938936, 4.396070865384, 0.03458935694, 0.007398261487, 6.766191891649, 0.001889491719, 1.000279332828, 6.74428212096, -0.000801681546, 0.147838214784, -6.616464185146, 1.801952580195, 0.001889491719, 6.77311768487, 0.00881528494, 1.001303206808, 6.732050926176, -0.01303287633, 0.145862552595, -6.618439847335, 1.805049088359, 0.00881528494), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, 9.731511460525, 0.028914625114, 0.006184502296, 6.77318577882, 0.00888337889, 1.001313273471, 6.74377371374, -0.001310088766, 0.146443514644, -6.617858885285, 1.803347280335, 0.00888337889, 6.752410446829, -0.011891953101, 0.998241954248, 6.732862933377, -0.012220869129, 0.147058823529, -6.6172435764, 1.798319327731, -0.011891953101), ('append', 22, 0.030640668524, 5.028408415186, 5.717595293323, 0.106795816915, 0.022842384166, 6.788334291842, 0.024031891912, 1.003552752448, 6.747433012532, 0.002349210026, 0.145048814505, -6.619253585425, 1.806136680614, 0.024031891912, 6.906691822049, 0.142389422119, 1.021050126635, 6.754449992292, 0.009366189786, 0.126436781609, -6.637865618321, 1.846264367816, 0.142389422119), ('arg', 3, 0.004178272981, 7.902877533102, 6.206501190182, 0.022887983066, 0.004895473597, 6.760439887437, -0.003862512493, 0.999428985834, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003862512493, 6.749528963571, -0.014773436358, 0.997815970445, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.014773436358), ('args', 7, 0.009749303621, 6.680485111765, 8.221505203483, 0.045144729721, 0.009655933062, 6.761515453607, -0.002786946323, 0.999587992056, 6.745024197634, -5.9604872e-05, 0.147838214784, -6.616464185146, 1.800557880056, -0.002786946323, 6.736270214242, -0.028032185688, 0.995855864503, 6.731585511038, -0.013498291468, 0.151898734177, -6.612403665753, 1.796061884669, -0.028032185688), ('argv', 3, 0.004178272981, 7.902877533102, 10.454931850809, 0.022887983066, 0.004895473597, 6.76013948219, -0.00416291774, 0.999384575453, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.00416291774, 6.748303007945, -0.015999391985, 0.997634731412, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.015999391985), ('attrib', 3, 0.004178272981, 7.902877533102, 4.615206497072, 0.022887983066, 0.004895473597, 6.770570614733, 0.006268214804, 1.000926660938, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.801952580195, 0.006268214804, 6.767964881471, 0.003662481541, 1.000541442609, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.801398601399, 0.003662481541), ('b', 7, 0.009749303621, 6.680485111765, 2.530309761247, 0.045144729721, 0.009655933062, 6.77468674921, 0.01038434928, 1.001535169285, 6.745024197634, -5.9604872e-05, 0.146443514644, -6.617858885285, 1.803347280335, 0.01038434928, 6.789853946727, 0.025551546798, 1.003777410483, 6.731585511038, -0.013498291468, 0.14064697609, -6.62365542384, 1.814345991561, 0.025551546798), ('base', 3, 0.004178272981, 7.902877533102, 8.149036641541, 0.022887983066, 0.004895473597, 6.761821868445, -0.002480531485, 0.999633290865, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.002480531485, 6.750953991206, -0.013348408724, 0.99802663927, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.013348408724), ('bool', 4, 0.005571030641, 7.487840033823, 7.073976348971, 0.028914625114, 0.006184502296, 6.77903367188, 0.01473127195, 1.002177796183, 6.74377371374, -0.001310088766, 0.145048814505, -6.619253585425, 1.806136680614, 0.01473127195, 6.756164294127, -0.008138105802, 0.998796903905, 6.732862933377, -0.012220869129, 0.147058823529, -6.6172435764, 1.801120448179, -0.008138105802), ('c', 6, 0.008356545961, 6.902877533102, 6.573711832916, 0.039983649859, 0.008552038056, 6.787610167229, 0.023307767299, 1.003445701555, 6.744687273059, -0.000396529447, 0.143654114365, -6.620648285564, 1.807531380753, 0.023307767299, 6.765118971358, 0.000816571429, 1.000120717759, 6.731647477201, -0.013436325305, 0.14606741573, -6.618234984199, 1.804775280899, 0.000816571429), ('cand', 4, 0.005571030641, 7.487840033823, 6.429592158695, 0.028914625114, 0.006184502296, 6.758726267206, -0.005576132724, 0.999175652951, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.799163179916, -0.005576132724, 6.751886027236, -0.012416372694, 0.998164426727, 6.732862933377, -0.012220869129, 0.148459383754, -6.615843016176, 1.798319327731, -0.012416372694), ('candidates', 4, 0.005571030641, 7.487840033823, 7.232410257098, 0.028914625114, 0.006184502296, 6.76044264366, -0.003859756269, 0.9994293933, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.799163179916, -0.003859756269, 6.729104384603, -0.035198015327, 0.994796504762, 6.732862933377, -0.012220869129, 0.151260504202, -6.613041895728, 1.791316526611, -0.035198015327), ('check', 10, 0.013927576602, 6.165911938936, 6.157735837838, 0.059524853427, 0.012731674411, 6.769938193963, 0.005635794033, 1.000833167073, 6.745788837085, 0.000705034578, 0.147838214784, -6.616464185146, 1.801952580195, 0.005635794033, 6.764587458628, 0.000285058698, 1.000042141625, 6.733029712319, -0.012054090187, 0.149717514124, -6.614584885805, 1.803672316384, 0.000285058698), ('checks', 43, 0.059888579387, 4.061575279121, 2.873723631498, 0.168602488154, 0.03606211289, 6.77073418705, 0.00643178712, 1.000950842635, 6.748804313737, 0.003720511231, 0.146443514644, -6.617858885285, 1.801952580195, 0.00643178712, 6.97133262548, 0.207030225551, 1.030606293644, 6.826936892481, 0.081853089975, 0.118518518519, -6.645783881411, 1.868148148148, 0.207030225551), ('colour', 7, 0.009749303621, 6.680485111765, 6.16361929819, 0.045144729721, 0.009655933062, 6.761033856953, -0.003268542977, 0.999516795261, 6.745024197634, -5.9604872e-05, 0.147838214784, -6.616464185146, 1.800557880056, -0.003268542977, 6.763157201223, -0.001145198706, 0.999830699658, 6.731585511038, -0.013498291468, 0.147679324895, -6.616623075035, 1.803094233474, -0.001145198706), ('counts', 10, 0.013927576602, 6.165911938936, 7.26571573782, 0.059524853427, 0.012731674411, 6.77190601517, 0.00760361524, 1.001124079734, 6.745788837085, 0.000705034578, 0.146443514644, -6.617858885285, 1.803347280335, 0.00760361524, 6.756212702665, -0.008089697264, 0.998804060377, 6.733029712319, -0.012054090187, 0.149717514124, -6.614584885805, 1.803672316384, -0.008089697264), ('detail', 10, 0.013927576602, 6.165911938936, 7.190230754682, 0.059524853427, 0.012731674411, 6.761175385132, -0.003127014798, 0.999537718066, 6.745788837085, 0.000705034578, 0.147838214784, -6.616464185146, 1.799163179916, -0.003127014798, 6.732379368242, -0.031923031688, 0.995280661656, 6.733029712319, -0.012054090187, 0.152542372881, -6.611760027048, 1.795197740113, -0.031923031688), ('diffuse', 4, 0.005571030641, 7.487840033823, 7.814521216642, 0.028914625114, 0.006184502296, 6.760618442604, -0.003683957325, 0.99945538252, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.003683957325, 6.75285737452, -0.011445025409, 0.99830802576, 6.732862933377, -0.012220869129, 0.148459383754, -6.615843016176, 1.799719887955, -0.011445025409), ('exc', 4, 0.005571030641, 7.487840033823, 7.396043121278, 0.028914625114, 0.006184502296, 6.761100678106, -0.003201721824, 0.99952667376, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.003201721824, 6.744242135415, -0.020060264515, 0.997034392709, 6.732862933377, -0.012220869129, 0.148459383754, -6.615843016176, 1.798319327731, -0.020060264515), ('expected', 5, 0.006963788301, 7.165911938936, 8.368475230803, 0.03458935694, 0.007398261487, 6.760514593513, -0.003787806416, 0.99944003, 6.74428212096, -0.000801681546, 0.147838214784, -6.616464185146, 1.800557880056, -0.003787806416, 6.746191163592, -0.018111236338, 0.997322527104, 6.732050926176, -0.01303287633, 0.150070126227, -6.614232273703, 1.798036465638, -0.018111236338), ('failed', 5, 0.006963788301, 7.165911938936, 7.863501093816, 0.03458935694, 0.007398261487, 6.78398827933, 0.019685879401, 1.002910260103, 6.74428212096, -0.000801681546, 0.143654114365, -6.620648285564, 1.807531380753, 0.019685879401, 6.765476594949, 0.001174195019, 1.000173587009, 6.732050926176, -0.01303287633, 0.147265077139, -6.617037322791, 1.803646563815, 0.001174195019), ('found', 3, 0.004178272981, 7.902877533102, 9.476516565351, 0.022887983066, 0.004895473597, 6.760538601849, -0.00376379808, 0.99944357927, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.00376379808, 6.74900902892, -0.015293371009, 0.997739105956, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.015293371009), ('g', 6, 0.008356545961, 6.902877533102, 2.32349681561, 0.039983649859, 0.008552038056, 6.775300596463, 0.010998196533, 1.001625917335, 6.744687273059, -0.000396529447, 0.145048814505, -6.619253585425, 1.804741980474, 0.010998196533, 6.776214704701, 0.011912304771, 1.001761054439, 6.731647477201, -0.013436325305, 0.143258426966, -6.621043972963, 1.808988764045, 0.011912304771), ('get', 4, 0.005571030641, 7.487840033823, 9.397899410807, 0.028914625114, 0.006184502296, 6.758950009495, -0.005352390435, 0.999208729871, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.005352390435, 6.765027691417, 0.000725291488, 1.000107223398, 6.732862933377, -0.012220869129, 0.148459383754, -6.615843016176, 1.801120448179, 0.000725291488), ('group', 13, 0.018105849582, 5.787400315682, 7.415854311805, 0.072631981547, 0.015535136798, 6.764831312201, 0.000528912271, 1.000078191695, 6.746341431773, 0.001257629266, 0.147838214784, -6.616464185146, 1.801952580195, 0.000528912271, 6.740836176817, -0.023466223113, 0.996530873145, 6.736382627783, -0.008701174723, 0.151773049645, -6.612529350284, 1.798581560284, -0.023466223113), ('help', 5, 0.006963788301, 7.165911938936, 4.278661747405, 0.03458935694, 0.007398261487, 6.770620658417, 0.006318258487, 1.000934059141, 6.74428212096, -0.000801681546, 0.146443514644, -6.617858885285, 1.803347280335, 0.006318258487, 6.789689466063, 0.025387066133, 1.0037530945, 6.732050926176, -0.01303287633, 0.143057503506, -6.621244896423, 1.809256661992, 0.025387066133), ('hint', 5, 0.006963788301, 7.165911938936, 8.887064450854, 0.03458935694, 0.007398261487, 6.759882217574, -0.004420182356, 0.999346542763, 6.74428212096, -0.000801681546, 0.147838214784, -6.616464185146, 1.799163179916, -0.004420182356, 6.746443832079, -0.017858567851, 0.997359880325, 6.732050926176, -0.01303287633, 0.148667601683, -6.615634798247, 1.798036465638, -0.017858567851), ('is_file', 10, 0.013927576602, 6.165911938936, 5.391253087702, 0.059524853427, 0.012731674411, 6.767964091814, 0.003661691884, 1.00054132587, 6.745788837085, 0.000705034578, 0.147838214784, -6.616464185146, 1.801952580195, 0.003661691884, 6.76463517069, 0.00033277076, 1.000049195134, 6.733029712319, -0.012054090187, 0.148305084746, -6.615997315184, 1.803672316384, 0.00033277076), ('join', 3, 0.004178272981, 7.902877533102, 10.466932258868, 0.022887983066, 0.004895473597, 6.760359919214, -0.003942480715, 0.99941716374, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003942480715, 6.748533887871, -0.015768512059, 0.997668863524, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.015768512059), ('len', 4, 0.005571030641, 7.487840033823, 10.045560727085, 0.028914625114, 0.006184502296, 6.758200532375, -0.006101867554, 0.999097930992, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.006101867554, 6.763643682522, -0.000658717408, 0.999902618575, 6.732862933377, -0.012220869129, 0.147058823529, -6.6172435764, 1.802521008403, -0.000658717408), ('line', 3, 0.004178272981, 7.902877533102, 10.688702899315, 0.022887983066, 0.004895473597, 6.76025231651, -0.00405008342, 0.999401256304, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.00405008342, 6.72607970791, -0.038222692019, 0.994349351972, 6.734185324556, -0.01089847795, 0.152447552448, -6.611854847482, 1.791608391608, -0.038222692019), ('lines', 6, 0.008356545961, 6.902877533102, 7.758008121867, 0.039983649859, 0.008552038056, 6.759246519195, -0.005055880735, 0.999252564354, 6.744687273059, -0.000396529447, 0.147838214784, -6.616464185146, 1.799163179916, -0.005055880735, 6.753118456089, -0.011183943841, 0.998346622729, 6.731647477201, -0.013436325305, 0.148876404494, -6.615425995435, 1.797752808989, -0.011183943841), ('link', 7, 0.009749303621, 6.680485111765, 8.498037056585, 0.045144729721, 0.009655933062, 6.751110568975, -0.013191830955, 0.998049786929, 6.745024197634, -5.9604872e-05, 0.147838214784, -6.616464185146, 1.799163179916, -0.013191830955, 6.747453123755, -0.016849276175, 0.997509088864, 6.731585511038, -0.013498291468, 0.147679324895, -6.616623075035, 1.800281293952, -0.016849276175), ('list', 12, 0.016713091922, 5.902877533102, 6.001174210343, 0.068382667174, 0.014626257835, 6.761127604753, -0.003174795177, 0.999530654458, 6.746173559913, 0.001089757407, 0.147838214784, -6.616464185146, 1.800557880056, -0.003174795177, 6.802575874306, 0.038273474377, 1.005658155433, 6.735083262681, -0.010000539825, 0.1388101983, -6.625492201629, 1.817280453258, 0.038273474377), ('m', 3, 0.004178272981, 7.902877533102, 9.358890540876, 0.022887983066, 0.004895473597, 6.760409505101, -0.003892894829, 0.999424494264, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003892894829, 6.739332216555, -0.024970183374, 0.996308535323, 6.734185324556, -0.01089847795, 0.14965034965, -6.614652050279, 1.795804195804, -0.024970183374), ('matched', 6, 0.008356545961, 6.902877533102, 7.013121786886, 0.039983649859, 0.008552038056, 6.761232175011, -0.003070224919, 0.999546113592, 6.744687273059, -0.000396529447, 0.147838214784, -6.616464185146, 1.800557880056, -0.003070224919, 6.749243895137, -0.015058504792, 0.997773827381, 6.731647477201, -0.013436325305, 0.147471910112, -6.616830489817, 1.800561797753, -0.015058504792), ('minimum', 3, 0.004178272981, 7.902877533102, 7.826761922425, 0.022887983066, 0.004895473597, 6.766657164161, 0.002354764231, 1.000348116345, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.801952580195, 0.002354764231, 6.761270636814, -0.003031763115, 0.999551799589, 6.734185324556, -0.01089847795, 0.146853146853, -6.617449253077, 1.802797202797, -0.003031763115), ('missing', 4, 0.005571030641, 7.487840033823, 9.311324121028, 0.028914625114, 0.006184502296, 6.761346565919, -0.002955834011, 0.999563024561, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.002955834011, 6.743642934724, -0.020659465206, 0.996945809932, 6.732862933377, -0.012220869129, 0.148459383754, -6.615843016176, 1.796918767507, -0.020659465206), ('model', 3, 0.004178272981, 7.902877533102, 9.771395133844, 0.022887983066, 0.004895473597, 6.760635641864, -0.003666758066, 0.999457925171, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003666758066, 6.739375154688, -0.024927245241, 0.996314883078, 6.734185324556, -0.01089847795, 0.14965034965, -6.614652050279, 1.795804195804, -0.024927245241), ('name', 12, 0.016713091922, 5.902877533102, 7.272782683504, 0.068382667174, 0.014626257835, 6.764357764022, 5.5364092e-05, 1.000008184745, 6.746173559913, 0.001089757407, 0.147838214784, -6.616464185146, 1.800557880056, 5.5364092e-05, 6.728397109806, -0.035905290123, 0.99469194486, 6.735083262681, -0.010000539825, 0.150141643059, -6.61416075687, 1.796033994334, -0.035905290123), ('ok', 5, 0.006963788301, 7.165911938936, 8.688268038973, 0.03458935694, 0.007398261487, 6.762285799957, -0.002016599973, 0.999701876135, 6.74428212096, -0.000801681546, 0.147838214784, -6.616464185146, 1.800557880056, -0.002016599973, 6.742423401013, -0.021878998917, 0.996765520282, 6.732050926176, -0.01303287633, 0.148667601683, -6.615634798247, 1.796633941094, -0.021878998917), ('os', 3, 0.004178272981, 7.902877533102, 8.088276496128, 0.022887983066, 0.004895473597, 6.761358956693, -0.002943443237, 0.99956485635, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.002943443237, 6.749773908139, -0.014528491791, 0.997852181802, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.014528491791), ('p', 4, 0.005571030641, 7.487840033823, 8.303502931969, 0.028914625114, 0.006184502296, 6.767110340142, 0.002807940213, 1.000415111573, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.801952580195, 0.002807940213, 6.75155383326, -0.01274856667, 0.998115316863, 6.732862933377, -0.012220869129, 0.148459383754, -6.615843016176, 1.799719887955, -0.01274856667), ('parser', 7, 0.009749303621, 6.680485111765, 4.825990364713, 0.045144729721, 0.009655933062, 6.75948709271, -0.00481530722, 0.999288129517, 6.745024197634, -5.9604872e-05, 0.147838214784, -6.616464185146, 1.800557880056, -0.00481530722, 6.778417027794, 0.014114627865, 1.002086634664, 6.731585511038, -0.013498291468, 0.144866385373, -6.619436014557, 1.807313642757, 0.014114627865), ('path', 10, 0.013927576602, 6.165911938936, 5.884362164773, 0.059524853427, 0.012731674411, 6.769928689044, 0.005626289114, 1.000831761914, 6.745788837085, 0.000705034578, 0.146443514644, -6.617858885285, 1.803347280335, 0.005626289114, 6.775192318568, 0.010889918639, 1.001609910083, 6.733029712319, -0.012054090187, 0.14406779661, -6.62023460332, 1.809322033898, 0.010889918639), ('plugin', 4, 0.005571030641, 7.487840033823, 7.667869230605, 0.028914625114, 0.006184502296, 6.761308487939, -0.002993911991, 0.999557395306, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.002993911991, 6.756565665923, -0.007736734007, 0.998856240666, 6.732862933377, -0.012220869129, 0.147058823529, -6.6172435764, 1.801120448179, -0.007736734007), ('print', 3, 0.004178272981, 7.902877533102, 10.308621064993, 0.022887983066, 0.004895473597, 6.760118332251, -0.004184067679, 0.999381448754, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.004184067679, 6.748203884098, -0.016098515832, 0.997620077448, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.016098515832), ('proc', 8, 0.011142061281, 6.487840033823, 5.510994640906, 0.050106161865, 0.01071712574, 6.77146542337, 0.007163023441, 1.001058944887, 6.745312630125, 0.000228827618, 0.146443514644, -6.617858885285, 1.803347280335, 0.007163023441, 6.772404994699, 0.00810259477, 1.001197846325, 6.731817504412, -0.013266298094, 0.147887323944, -6.616415075986, 1.804225352113, 0.00810259477), ('r', 7, 0.009749303621, 6.680485111765, 4.409297254186, 0.045144729721, 0.009655933062, 6.778747395942, 0.014444996013, 1.002135474608, 6.745024197634, -5.9604872e-05, 0.145048814505, -6.619253585425, 1.806136680614, 0.014444996013, 6.783103902253, 0.018801502323, 1.002779518302, 6.731585511038, -0.013498291468, 0.142053445851, -6.622248954079, 1.811533052039, 0.018801502323), ('readme', 3, 0.004178272981, 7.902877533102, 10.610967271882, 0.022887983066, 0.004895473597, 6.760561603047, -0.003740796883, 0.99944697965, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003740796883, 6.749004258733, -0.015298141197, 0.997738400756, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.015298141197), ('rel', 9, 0.012534818942, 6.317915032381, 4.499407342243, 0.054893043072, 0.011740984002, 6.762491941339, -0.001810458591, 0.999732351027, 6.745564805114, 0.000481002608, 0.147838214784, -6.616464185146, 1.800557880056, -0.001810458591, 6.733477856259, -0.030824543671, 0.995443056527, 6.732308038576, -0.01277576393, 0.148095909732, -6.616206490198, 1.798307475317, -0.030824543671), ('returncode', 4, 0.005571030641, 7.487840033823, 9.475357740228, 0.028914625114, 0.006184502296, 6.769724014206, 0.005421614276, 1.000801503829, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.801952580195, 0.005421614276, 6.769199559423, 0.004897159493, 1.000723971107, 6.732862933377, -0.012220869129, 0.148459383754, -6.615843016176, 1.802521008403, 0.004897159493), ('rgb', 8, 0.011142061281, 6.487840033823, 5.19833060722, 0.050106161865, 0.01071712574, 6.770709341722, 0.006406941792, 1.000947169629, 6.745312630125, 0.000228827618, 0.147838214784, -6.616464185146, 1.801952580195, 0.006406941792, 6.755910387271, -0.008392012658, 0.998759367609, 6.731817504412, -0.013266298094, 0.149295774648, -6.615006625282, 1.8, -0.008392012658), ('root', 23, 0.032033426184, 4.964278077766, 4.933518427463, 0.110226229975, 0.023576109655, 6.775388141258, 0.011085741329, 1.001638859512, 6.74752450437, 0.002440701863, 0.147838214784, -6.616464185146, 1.803347280335, 0.011085741329, 6.801188283821, 0.036885883891, 1.005453021126, 6.757046075386, 0.01196227288, 0.145323741007, -6.618978658923, 1.81726618705, 0.036885883891), ('run', 4, 0.005571030641, 7.487840033823, 6.938799817194, 0.028914625114, 0.006184502296, 6.778207601273, 0.013905201343, 1.002055674114, 6.74377371374, -0.001310088766, 0.146443514644, -6.617858885285, 1.804741980474, 0.013905201343, 6.767956469987, 0.003654070057, 1.000540199098, 6.732862933377, -0.012220869129, 0.145658263305, -6.618644136624, 1.803921568627, 0.003654070057), ('s', 6, 0.008356545961, 6.902877533102, 5.865027382441, 0.039983649859, 0.008552038056, 6.783021523868, 0.018719123939, 1.002767339902, 6.744687273059, -0.000396529447, 0.145048814505, -6.619253585425, 1.806136680614, 0.018719123939, 6.772552306935, 0.008249907005, 1.001219624215, 6.731647477201, -0.013436325305, 0.144662921348, -6.619639478581, 1.806179775281, 0.008249907005), ('shutil', 3, 0.004178272981, 7.902877533102, 3.671547170795, 0.022887983066, 0.004895473597, 6.771667383174, 0.007364983244, 1.001088801595, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.801952580195, 0.007364983244, 6.769231288537, 0.004928888607, 1.000728661777, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.801398601399, 0.004928888607), ('spec', 4, 0.005571030641, 7.487840033823, 8.482036781052, 0.028914625114, 0.006184502296, 6.761931772567, -0.002370627362, 0.99964953853, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.002370627362, 6.747425784455, -0.016876615475, 0.997505047161, 6.732862933377, -0.012220869129, 0.148459383754, -6.615843016176, 1.798319327731, -0.016876615475), ('st_size', 3, 0.004178272981, 7.902877533102, 8.832948377687, 0.022887983066, 0.004895473597, 6.769798521821, 0.005496121891, 1.000812518656, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.801952580195, 0.005496121891, 6.769458787578, 0.005156387648, 1.000762294076, 6.734185324556, -0.01089847795, 0.146853146853, -6.617449253077, 1.802797202797, 0.005156387648), ('stat', 3, 0.004178272981, 7.902877533102, 3.55983842892, 0.022887983066, 0.004895473597, 6.769788634199, 0.00548623427, 1.00081105692, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.801952580195, 0.00548623427, 6.769458787578, 0.005156387648, 1.000762294076, 6.734185324556, -0.01089847795, 0.146853146853, -6.617449253077, 1.802797202797, 0.005156387648), ('status', 5, 0.006963788301, 7.165911938936, 7.87347086053, 0.03458935694, 0.007398261487, 6.757639562376, -0.006662837554, 0.999015000046, 6.74428212096, -0.000801681546, 0.147838214784, -6.616464185146, 1.799163179916, -0.006662837554, 6.756672929935, -0.007629469995, 0.998872098031, 6.732050926176, -0.01303287633, 0.147265077139, -6.617037322791, 1.800841514727, -0.007629469995), ('str', 21, 0.029247910864, 5.095522611044, 4.143027938778, 0.103302074872, 0.022095113344, 6.769623298529, 0.0053208986, 1.000786614537, 6.747337160717, 0.002253358211, 0.147838214784, -6.616464185146, 1.801952580195, 0.0053208986, 6.795658484164, 0.031356084234, 1.004635523721, 6.751958449588, 0.006874647082, 0.144906743185, -6.619395656745, 1.810616929699, 0.031356084234), ('strict', 4, 0.005571030641, 7.487840033823, 8.913994635985, 0.028914625114, 0.006184502296, 6.758777395806, -0.005525004124, 0.999183211542, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.005525004124, 6.762496028157, -0.001806371773, 0.999732955201, 6.732862933377, -0.012220869129, 0.147058823529, -6.6172435764, 1.802521008403, -0.001806371773), ('subprocess', 4, 0.005571030641, 7.487840033823, 4.963057736707, 0.028914625114, 0.006184502296, 6.770590808766, 0.006288408836, 1.00092964632, 6.74377371374, -0.001310088766, 0.146443514644, -6.617858885285, 1.803347280335, 0.006288408836, 6.76618389106, 0.00188149113, 1.000278150062, 6.732862933377, -0.012220869129, 0.145658263305, -6.618644136624, 1.803921568627, 0.00188149113), ('tail', 3, 0.004178272981, 7.902877533102, 9.61928265509, 0.022887983066, 0.004895473597, 6.760727950278, -0.003574449652, 0.999471571577, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003574449652, 6.743772876788, -0.020529523142, 0.996965019905, 6.734185324556, -0.01089847795, 0.14965034965, -6.614652050279, 1.795804195804, -0.020529523142), ('text', 5, 0.006963788301, 7.165911938936, 9.269106595794, 0.03458935694, 0.007398261487, 6.750475552754, -0.013826847176, 0.997955909367, 6.74428212096, -0.000801681546, 0.147838214784, -6.616464185146, 1.799163179916, -0.013826847176, 6.739716173774, -0.024586226156, 0.996365297602, 6.732050926176, -0.01303287633, 0.148667601683, -6.615634798247, 1.798036465638, -0.024586226156), ('tool', 4, 0.005571030641, 7.487840033823, 8.74427854275, 0.028914625114, 0.006184502296, 6.760992574567, -0.003309825362, 0.999510692283, 6.74377371374, -0.001310088766, 0.147838214784, -6.616464185146, 1.800557880056, -0.003309825362, 6.736348444747, -0.027953955183, 0.995867429702, 6.732862933377, -0.012220869129, 0.149859943978, -6.614442455952, 1.795518207283, -0.027953955183), ('tuple', 3, 0.004178272981, 7.902877533102, 4.938208459593, 0.022887983066, 0.004895473597, 6.788330472699, 0.024028072769, 1.003552187846, 6.74308999687, -0.001993805636, 0.143654114365, -6.620648285564, 1.807531380753, 0.024028072769, 6.773191140713, 0.008888740783, 1.001314066146, 6.734185324556, -0.01089847795, 0.145454545455, -6.618847854475, 1.804195804196, 0.008888740783), ('validator', 3, 0.004178272981, 7.902877533102, 10.976248135857, 0.022887983066, 0.004895473597, 6.760805297684, -0.003497102246, 0.999483006223, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003497102246, 6.747727257153, -0.016575142777, 0.997549615349, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.797202797203, -0.016575142777), ('visual', 3, 0.004178272981, 7.902877533102, 9.778196828288, 0.022887983066, 0.004895473597, 6.760618395874, -0.003684004056, 0.999455375612, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003684004056, 6.749042315712, -0.015260084217, 0.997744026905, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.015260084217), ('visuals', 3, 0.004178272981, 7.902877533102, 10.650536883668, 0.022887983066, 0.004895473597, 6.760486184275, -0.003816215655, 0.999435830123, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003816215655, 6.748821941029, -0.015480458901, 0.997711447835, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.015480458901), ('w', 3, 0.004178272981, 7.902877533102, 6.521739962727, 0.022887983066, 0.004895473597, 6.769535852704, 0.005233452774, 1.000773686992, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.801952580195, 0.005233452774, 6.75799205712, -0.00631034281, 0.999067111073, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.8, -0.00631034281), ('which', 3, 0.004178272981, 7.902877533102, 9.4681929647, 0.022887983066, 0.004895473597, 6.771673905471, 0.007371505542, 1.001089765819, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.801952580195, 0.007371505542, 6.769231288537, 0.004928888607, 1.000728661777, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.801398601399, 0.004928888607), ('world', 8, 0.011142061281, 6.487840033823, 7.112009996986, 0.050106161865, 0.01071712574, 6.768911162957, 0.004608763028, 1.000681336043, 6.745312630125, 0.000228827618, 0.146443514644, -6.617858885285, 1.803347280335, 0.004608763028, 6.75720481264, -0.00709758729, 0.99895072886, 6.731817504412, -0.013266298094, 0.147887323944, -6.616415075986, 1.802816901408, -0.00709758729), ('wrong', 3, 0.004178272981, 7.902877533102, 10.379643123859, 0.022887983066, 0.004895473597, 6.760386374115, -0.003916025815, 0.999421074697, 6.74308999687, -0.001993805636, 0.147838214784, -6.616464185146, 1.800557880056, -0.003916025815, 6.748731908825, -0.015570491105, 0.997698137933, 6.734185324556, -0.01089847795, 0.148251748252, -6.616050651678, 1.798601398601, -0.015570491105)], (83, (0.000394737075, -0.008138105802, -0.038222692019, 0.207030225551), (0.00214147381, -0.001810458591, -0.013826847176, 0.024031891912)), ((0, 40, 11, 18, 11, 3), ([], ['Optional', 'PASS', 'Path', 'allow_unbuilt', 'arg', 'args', 'argv', 'base', 'cand', 'candidates', 'detail', 'diffuse', 'exc', 'expected', 'found', 'group', 'hint', 'join', 'line', 'lines', 'link', 'm', 'matched', 'missing', 'model', 'name', 'ok', 'os', 'p', 'print', 'readme', 'rel', 'spec', 'tail', 'text', 'tool', 'validator', 'visual', 'visuals', 'wrong'], ['bool', 'colour', 'counts', 'len', 'minimum', 'plugin', 'rgb', 'status', 'strict', 'w', 'world'], ['WARN', 'add_argument', 'attrib', 'c', 'check', 'failed', 'get', 'is_file', 'proc', 'returncode', 'run', 's', 'shutil', 'st_size', 'stat', 'subprocess', 'tuple', 'which'], ['FAIL', 'action', 'b', 'g', 'help', 'list', 'parser', 'path', 'r', 'root', 'str'], ['Check', 'append', 'checks']), [('checks', 43, 0.207030225551, 0.00643178712), ('Check', 33, 0.186636897284, 0.001319036956), ('root', 23, 0.036885883891, 0.011085741329), ('append', 22, 0.142389422119, 0.024031891912), ('str', 21, 0.031356084234, 0.0053208986), ('FAIL', 19, 0.023542467276, 0.006193951115), ('WARN', 14, 0.007529873279, 0.008541278921), ('PASS', 13, -0.014723029105, 0.007927345791), ('group', 13, -0.023466223113, 0.000528912271), ('Path', 12, -0.010855397488, -0.001031766157)], [('Optional', 3, -0.015014898598, -0.002358727471), ('arg', 3, -0.014773436358, -0.003862512493), ('argv', 3, -0.015999391985, -0.00416291774), ('attrib', 3, 0.003662481541, 0.006268214804), ('base', 3, -0.013348408724, -0.002480531485), ('found', 3, -0.015293371009, -0.00376379808), ('join', 3, -0.015768512059, -0.003942480715), ('line', 3, -0.038222692019, -0.00405008342), ('m', 3, -0.024970183374, -0.003892894829), ('minimum', 3, -0.003031763115, 0.002354764231)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-ppm inventory")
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
