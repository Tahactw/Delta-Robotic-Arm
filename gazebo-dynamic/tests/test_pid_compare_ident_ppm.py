import ast,collections,math,os,unittest
# Distinct case-sensitively; PPM prediction-by-partial-matching profile.
# PPM-B convention: symbol (c-1/2)/T, escape D/(2T); these already sum to 1
# over seen symbols plus escape, so renormalization factor is 1.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 3245.925396071445, 6.89156135047, 0.211022234441, 1.031587605547, 0.96937961897, 52, 0.110403397028, 63, 0.133757961783, 209, 0.443736730361, 147, 0.312101910828, 419, 356, 147, 1.957537154989, 6.89156135047, 8.199672344836, 3.296881683549, 0.263034405834, 12.864590150139, 0.099294081522, 0.003401360544, 0.000134082619, 0.833333333333, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576), [(-522.074603928555, 0.861445168809, 522.074603928555), (-522.074603928555, 0.861445168809, 522.074603928555), (89.925396071445, 1.028493471506, -89.925396071445), (99.391472421747, 1.031587605547, -99.391472421747), (97.391472421747, 1.030932324308, -97.391472421747), (-1003.074603928555, 0.763926899523, 1003.074603928555), (290.792359062747, 1.098402459524, -290.792359062747)], [(0, 17), (1, 55), (2, 20), (3, 21), (4, 8), (5, 11), (6, 43), (7, 55), (8, 85), (9, 92), (10, 45), (11, 18), (12, 1)], ([('insert', -1, 7.199672344836), ('path', -1, 8.199672344836), ('sys', -1, 8.199672344836), ('dirname', -1, 8.199672344836), ('path', 0, 3.0), ('os', -1, 9.369597346279), ('__file__', -1, 8.337175868586), ('KP', -1, 8.315149562256), ('KD', -1, 8.299208018387), ('KI_PID', -1, 8.287135186087)], [('out_dir', 2, 1.321928094887), ('args', 2, 0.415037499279), ('dpi', -1, 11.282974991531), ('print', -1, 9.277674856838), ('dumps', -1, 9.272428687272), ('json', 0, 9.257387842693), ('out', 1, 1.0), ('indent', 0, 11.26209484537), ('__name__', -1, 10.274290386183), ('main', 0, 9.269126679149)]), ((1, ['main']), (1, ['x'])), ([(1, 471, 147.0, 147, 0.0), (147, 470, 2.414965986395, 14, 0.360544217687), (354, 469, 1.177966101695, 7, 0.802259887006)], [(('axes', 'col'), 8, 7), (('float', 'x'), 7, 4), (('_', '_'), 6, 4), (('x', 'r'), 6, 5), (('x', 'x'), 5, 2), (('_', 'rows'), 4, 4), (('e', '_'), 4, 2), (('os', 'out_dir'), 4, 1), (('out_dir', 'args'), 4, 4), (('path', 'os'), 4, 2)]), [(('r',), 18, 10), (('rows',), 18, 14), (('x',), 18, 7), (('_',), 15, 6), (('p',), 12, 8), (('axes',), 9, 2), (('col',), 9, 7), (('path',), 9, 6), (('t',), 9, 6), (('ki',), 8, 6)], [(1, 7.199672344836, 7.199672344836, 0.0, 0.0), (2, 15.399344689673, 7.699672344836, 8.199672344836, 2.138895209685), (4, 31.798689379345, 7.949672344836, 16.399344689673, 2.06493782821), (8, 60.820612156467, 7.602576519558, 29.021922777121, 1.912676696542), (16, 126.981479153417, 7.936342447089, 66.16086699695, 2.087803372099), (32, 248.506888360224, 7.765840261257, 121.525409206807, 1.957032553228), (64, 433.622590061158, 6.775352969706, 185.115701700934, 1.744911752436), (128, 915.094731755782, 7.149177591842, 481.472141694624, 2.110348382972), (256, 1776.22962280105, 6.938396964067, 861.134891045268, 1.941033601399), (471, 3245.925396071445, 6.89156135047, 1469.695773270395, 1.827424424412)], [(7.384730467884, 0.704191351855, 0.687898089172, 0.312101910828, 0.493169117414, 1.071561304084), (6.871629038572, 0.191089922543, 0.244161358811, 1.067940552017, -0.019932311898, 0.99710772191), (6.918478700587, 0.237939584558, 0.065817409766, 2.891719745223, 0.026917350117, 1.003905842051), (6.937586980842, 0.257047864813, 0.042462845011, 3.849256900212, 0.046025630372, 1.00667854903), (8.622659108153, 1.942119992124, 0.110403397028, 1.957537154989, 1.731097757683, 1.251190937677), (7.073209934304, 0.392670818274, 0.110403397028, 1.957537154989, 0.181648583833, 1.0263581175), (7.073209934304, 0.392670818274, 0.110403397028, 1.957537154989, 0.181648583833, 1.0263581175), (7.384730467884, 0.704191351855, 0.0, 2.312101910828, 0.493169117414, 1.071561304084), (6.922431945349, 0.24189282932, 0.110403397028, 1.957537154989, 0.030870594878, 1.004479477626), (6.164034000932, -0.516505115097, 0.142250530786, 1.738853503185, -0.727527349539, 0.894432144976), (6.302251504905, -0.378287611124, 0.138424821002, 1.794749403341, -0.589309845565, 0.914488195694), (5.293519168726, -1.387019947303, 0.218683651805, 1.454352441614, -1.598042181745, 0.768116091481), (5.609246560607, -1.071292555422, 0.242038216561, 1.698513800425, -1.282314789863, 0.813929714233), (6.773460772025, 0.092921655996, 0.146496815287, 1.92144373673, -0.118100578445, 0.982863015732), (6.999632551293, 0.319093435264, 0.093418259023, 1.989384288747, 0.108071200823, 1.015681671442), (6.423647982903, -0.256891133126, 0.110403397028, 1.957537154989, -0.467913367567, 0.932103431462), (7.027934990659, 0.34739587463, 0.110403397028, 1.957537154989, 0.136373640189, 1.019788496866), (7.203663261298, 0.523124145269, 0.110403397028, 1.957537154989, 0.312101910828, 1.045287547329)], 0.589523980963135, [], [(6.709745762712, -0.181815587758, 0.973617649396, 6.688257907587, 0.007718791557, -0.189534379316, 9), (6.693617021277, -0.197944329194, 0.971277288393, 6.672793995676, -0.007745120353, -0.19019920884, 9)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(-0.406371309217, 0.939170880949, -0.617393543658, 0.910413110722, -6.490676527949), (-5.850030641453, 0.124317582781, -6.061052875894, 0.120510931027, -93.438330194769), (2.340692306476, 1.350374762549, 2.129670072035, 1.309025772787, 37.386194025569), (-1.401805974009, 0.790165741168, -1.61282820845, 0.765970565097, -22.390038188911), (0.020097826646, 1.003008413887, -0.190924407795, 0.972295914077, 0.321008124136), (-6.660441289383, 0.003008413887, -6.871463523824, 0.002916295107, -106.382436363733), (0.359800586731, 1.053858016618, 0.14877835229, 1.021588482598, 5.746835886469), (1.319460883971, 1.197508144336, 1.10843864953, 1.16083998867, 21.074799315058), (0.0, 1.0, -0.211022234441, 0.96937961897, 0.0), (0.004246284501, 1.000635620034, -0.20677594994, 0.969995776077, 0.067822847029), (0.511115333778, 1.076508096862, 0.300093099337, 1.043545008754, 8.163677466366), (-0.68696923549, 0.897168593199, -0.897991469931, 0.869696949027, -10.972465307198), (0.293366919456, 1.043913659416, 0.082344685015, 1.011948625403, 4.685738719751), (-0.194147930854, 0.97093828395, -0.405170165295, 0.941207783739, -3.100985205304), (0.184701840492, 1.027647744783, -0.026320393949, 0.996180779273, 2.950109600651), (0.094970887194, 1.014216051361, -0.116051347247, 0.983160369422, 1.516901647258), (0.0, 1.0, -0.211022234441, 0.96937961897, 0.0), (0.167156380737, 1.025021390914, -0.043865853704, 0.99363484536, 2.669868596382), (-0.528159700629, 0.920940557123, -0.73918193507, 0.892741006359, -8.435914874227), (0.369726898004, 1.055343871442, 0.158704663563, 1.023028839982, 5.905381714205), (-0.201175666464, 0.969886312621, -0.412197900905, 0.940188024173, -3.213234169575), (0.047923549253, 1.007173605067, -0.163098685188, 0.976333565517, 0.765448370049), (-0.054750609422, 0.991804462414, -0.265772843863, 0.961435031868, -0.874492089886), (-0.187221477956, 0.971975094419, -0.398243712397, 0.942212846677, -2.990353956927), (0.234595678216, 1.035116279411, 0.023573443775, 1.003420624526, 3.747027970772), (0.223602416104, 1.033470714297, 0.012580181663, 1.001825447242, 3.57144050498), (0.202547144894, 1.030318981953, -0.008475089547, 0.998770222143, 3.235139807732), (0.309166334236, 1.0462786504, 0.098144099795, 1.014241199462, 4.938091403963), (0.258236513792, 1.038655041054, 0.047214279351, 1.006851027938, 4.124626027272), (0.325021341142, 1.048651962888, 0.113999106701, 1.016541840216, 5.191332021197), (-6.61793064872, 0.009371768688, -6.828952883161, 0.00908480156, -105.703444487869), (0.32299278514, 1.048348311346, 0.111970550699, 1.016247486601, 5.158931355778), (-6.660801648883, 0.002954472207, -6.871823883324, 0.002864005142, -106.388192126743), (-5.257581542286, 0.21300041045, -5.468603776727, 0.206478256723, -83.975567015498), (-0.488853417947, 0.926824256328, -0.699875652388, 0.898444544451, -7.808103902784), (-6.625404273702, 0.00825305284, -6.836426508143, 0.008000341218, -105.822815322258)], [(86.674731810364, 1.844986645807, 70.518300717362, 1.593929853135), (84.606549992182, 1.824824068076, 68.45011889918, 1.576510900735), (105.071742243639, 2.024337972477, 88.915311150637, 1.748875925198), (161.065836104842, 2.570220960155, 144.909405011841, 2.220477815843), (116.089876458517, 2.131753087342, 99.933445365516, 1.841674514635), (74.424731810364, 1.725562146938, 58.268300717362, 1.49075605815), (74.424731810364, 1.725562146938, 58.268300717362, 1.49075605815), (96.314328413336, 1.938962482021, 80.157897320335, 1.675117915474), (116.297198720966, 2.133774259366, 100.140767627964, 1.843420655419), (69.24632439307, 1.675078170549, 53.089893300068, 1.447141695275), (62.66816856454, 1.610948132728, 46.511737471539, 1.391738160513), (-78.854168893791, 0.231255542535, -95.010599986793, 0.199787415148), (-95.80186572915, 0.066033485264, -111.958296822152, 0.057047970352), (-102.263166278808, 0.003042662392, -118.41959737181, 0.002628631719)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.155688926454, 8.879583249613), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.174031852189, 7.879583249613), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.170615266953, 7.294620748892), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.114637180959, 6.879583249613), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.031486738243, 6.557655154725), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.090978124553, 6.294620748892), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.042544327917, 6.072228327555), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.067602039626, 5.879583249613), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.055893063844, 5.70965824817), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.096522479262, 4.879257629481)], [('DT', 6, 0.012738853503, 6.294620748892, 6.132065784882, 0.055580874201, 0.012002961166, 6.902165391047, 0.010604040577, 1.001538699293, 6.68109215425, 0.000553038221, 0.110638297872, -6.780923052598, 1.959574468085, 0.010604040577, 6.88060911456, -0.01095223591, 0.998410775824, 6.667022364246, -0.013516751783, 0.111827956989, -6.779733393481, 1.956989247312, -0.01095223591), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, 7.299903672595, 0.032205387295, 0.006954910634, 6.887404391149, -0.004156959321, 0.999396804424, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.004156959321, 6.872856440041, -0.01870491043, 0.997285823999, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.955128205128, -0.01870491043), ('KD', 3, 0.006369426752, 7.294620748892, 3.294723506369, 0.032205387295, 0.006954910634, 6.91570030193, 0.02413895146, 1.003502682517, 6.678655458446, -0.001883657583, 0.108510638298, -6.783050712172, 1.963829787234, 0.02413895146, 6.901813366276, 0.010252015805, 1.001487618739, 6.667384165276, -0.013154950753, 0.108974358974, -6.782586991496, 1.961538461538, 0.010252015805), ('KI_PID', 3, 0.006369426752, 7.294620748892, 6.734338188307, 0.032205387295, 0.006954910634, 6.900088201984, 0.008526851514, 1.001237288777, 6.678655458446, -0.001883657583, 0.108510638298, -6.783050712172, 1.96170212766, 0.008526851514, 6.875105466385, -0.016455884085, 0.997612168963, 6.667384165276, -0.013154950753, 0.108974358974, -6.782586991496, 1.957264957265, -0.016455884085), ('KP', 3, 0.006369426752, 7.294620748892, 7.602584622214, 0.032205387295, 0.006954910634, 6.90334040112, 0.01177905065, 1.001709199128, 6.678655458446, -0.001883657583, 0.108510638298, -6.783050712172, 1.96170212766, 0.01177905065, 6.901813366276, 0.010252015805, 1.001487618739, 6.667384165276, -0.013154950753, 0.108974358974, -6.782586991496, 1.961538461538, 0.010252015805), ('Q_START', 4, 0.008492569002, 6.879583249613, 8.110195241174, 0.040497356543, 0.00874560188, 6.901082512873, 0.009521162403, 1.001381568257, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.959574468085, 0.009521162403, 6.883505359112, -0.008055991358, 0.998831035385, 6.66652973132, -0.014009384709, 0.111349036403, -6.780212314068, 1.957173447537, -0.008055991358), ('Q_STEP', 5, 0.010615711253, 6.557655154725, 5.094645332278, 0.04825286817, 0.010420442483, 6.901241366075, 0.009680015605, 1.001404618651, 6.680474081792, -6.5034237e-05, 0.110638297872, -6.780923052598, 1.959574468085, 0.009680015605, 6.901350792225, 0.009789441755, 1.001420496932, 6.666460508509, -0.01407860752, 0.111587982833, -6.779973367638, 1.961373390558, 0.009789441755), ('T_END', 3, 0.006369426752, 7.294620748892, 8.069048561141, 0.032205387295, 0.006954910634, 6.899377043533, 0.007815693063, 1.001134096131, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.959574468085, 0.007815693063, 6.884272280586, -0.007289069884, 0.998942319525, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.957264957265, -0.007289069884), ('_', 15, 0.031847133758, 4.972692654004, 4.373813923599, 0.109770952004, 0.023705573059, 6.886320500663, -0.005240849807, 0.999239526496, 6.684071421262, 0.003532305233, 0.110638297872, -6.780923052598, 1.957446808511, -0.005240849807, 6.943695440947, 0.052134090477, 1.007564917125, 6.690025040516, 0.009485924487, 0.103070175439, -6.788491175032, 1.984649122807, 0.052134090477), ('abs', 3, 0.006369426752, 7.294620748892, 8.733832777492, 0.032205387295, 0.006954910634, 6.887566289456, -0.003995061014, 0.999420296677, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.003995061014, 6.872824780692, -0.018736569778, 0.997281230069, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.955128205128, -0.018736569778), ('ap', 4, 0.008492569002, 6.879583249613, 6.493051264702, 0.040497356543, 0.00874560188, 6.886258209958, -0.005303140512, 0.999230487803, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.957446808511, -0.005303140512, 6.883096565892, -0.008464784579, 0.998771717446, 6.66652973132, -0.014009384709, 0.111349036403, -6.780212314068, 1.957173447537, -0.008464784579), ('args', 6, 0.012738853503, 6.294620748892, 4.789075136754, 0.055580874201, 0.012002961166, 6.887071386369, -0.004489964101, 0.999348483765, 6.68109215425, 0.000553038221, 0.110638297872, -6.780923052598, 1.957446808511, -0.004489964101, 6.911185489129, 0.019624138659, 1.002847560612, 6.667022364246, -0.013516751783, 0.105376344086, -6.786185006384, 1.967741935484, 0.019624138659), ('ax', 3, 0.006369426752, 7.294620748892, 9.725289653556, 0.032205387295, 0.006954910634, 6.87735724771, -0.01420410276, 0.997938913689, 6.678655458446, -0.001883657583, 0.114893617021, -6.776667733449, 1.951063829787, -0.01420410276, 6.861982405616, -0.029578944854, 0.995707947249, 6.667384165276, -0.013154950753, 0.115384615385, -6.776176735086, 1.948717948718, -0.029578944854), ('axes', 9, 0.019108280255, 5.70965824817, 6.283011316498, 0.075623570382, 0.016331279268, 6.883006449878, -0.008554900592, 0.998758641162, 6.682430857406, 0.001891741376, 0.110638297872, -6.780923052598, 1.957446808511, -0.008554900592, 6.952311534057, 0.060750183587, 1.008815155303, 6.671618171492, -0.008920944537, 0.108225108225, -6.783336242245, 1.974025974026, 0.060750183587), ('bench', 4, 0.008492569002, 6.879583249613, 8.798562588873, 0.040497356543, 0.00874560188, 6.888257059575, -0.003304290895, 0.999520530874, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.957446808511, -0.003304290895, 6.854727108918, -0.036834241552, 0.994655167432, 6.66652973132, -0.014009384709, 0.111349036403, -6.780212314068, 1.952890792291, -0.036834241552), ('c', 3, 0.006369426752, 7.294620748892, 9.465466620351, 0.032205387295, 0.006954910634, 6.886804399288, -0.004756951182, 0.999309742605, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.004756951182, 6.871544426827, -0.020016923643, 0.997095444323, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.955128205128, -0.020016923643), ('col', 9, 0.019108280255, 5.70965824817, 2.821167677361, 0.075623570382, 0.016331279268, 6.893158700352, 0.001597349882, 1.000231783452, 6.682430857406, 0.001891741376, 0.110638297872, -6.780923052598, 1.959574468085, 0.001597349882, 6.959958091961, 0.068396741491, 1.009924709077, 6.671618171492, -0.008920944537, 0.108225108225, -6.783336242245, 1.97619047619, 0.068396741491), ('ctl', 5, 0.010615711253, 6.557655154725, 6.169546518721, 0.04825286817, 0.010420442483, 6.888868748243, -0.002692602227, 0.999609289958, 6.680474081792, -6.5034237e-05, 0.110638297872, -6.780923052598, 1.957446808511, -0.002692602227, 6.879441906684, -0.012119443786, 0.998241408127, 6.666460508509, -0.01407860752, 0.111587982833, -6.779973367638, 1.957081545064, -0.012119443786), ('default', 3, 0.006369426752, 7.294620748892, 9.372234021654, 0.032205387295, 0.006954910634, 6.886893738253, -0.004667612217, 0.999322706136, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.004667612217, 6.871967222457, -0.019594128013, 0.997156794082, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.955128205128, -0.019594128013), ('e', 7, 0.014861995754, 6.072228327555, 6.567839969449, 0.062553366486, 0.013508704919, 6.913105352102, 0.021544001632, 1.003126142326, 6.681606143442, 0.001067027413, 0.104255319149, -6.787306031321, 1.965957446809, 0.021544001632, 6.868732244129, -0.022829106341, 0.996687382557, 6.668113963956, -0.012425152073, 0.112068965517, -6.779492384953, 1.956896551724, -0.022829106341), ('err', 3, 0.006369426752, 7.294620748892, 8.436067302083, 0.032205387295, 0.006954910634, 6.888097492045, -0.003463858425, 0.999497376828, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.003463858425, 6.863310032275, -0.028251318196, 0.995900592513, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.952991452991, -0.028251318196), ('f', 6, 0.012738853503, 6.294620748892, 7.407014051996, 0.055580874201, 0.012002961166, 6.889625170014, -0.001936180456, 0.999719050538, 6.68109215425, 0.000553038221, 0.110638297872, -6.780923052598, 1.957446808511, -0.001936180456, 6.856427321115, -0.035134029356, 0.99490187672, 6.667022364246, -0.013516751783, 0.113978494624, -6.777582855847, 1.952688172043, -0.035134029356), ('fig', 4, 0.008492569002, 6.879583249613, 8.585762718993, 0.040497356543, 0.00874560188, 6.887802288354, -0.003759062116, 0.999454541297, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.957446808511, -0.003759062116, 6.867401003029, -0.024160347442, 0.996494212819, 6.66652973132, -0.014009384709, 0.111349036403, -6.780212314068, 1.955032119914, -0.024160347442), ('float', 7, 0.014861995754, 6.072228327555, 7.768566565619, 0.062553366486, 0.013508704919, 6.906815827183, 0.015254476713, 1.002213500822, 6.681606143442, 0.001067027413, 0.108510638298, -6.783050712172, 1.96170212766, 0.015254476713, 6.932804735123, 0.041243384653, 1.005984621272, 6.668113963956, -0.012425152073, 0.103448275862, -6.788113074608, 1.974137931034, 0.041243384653), ('gazebo', 3, 0.006369426752, 7.294620748892, 10.058177708744, 0.032205387295, 0.006954910634, 6.886957460272, -0.004603890198, 0.999331952519, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.004603890198, 6.871980840303, -0.019580510167, 0.9971587701, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.955128205128, -0.019580510167), ('inertia', 4, 0.008492569002, 6.879583249613, 7.257788197187, 0.040497356543, 0.00874560188, 6.895168027847, 0.003606677376, 1.000523346916, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.959574468085, 0.003606677376, 6.855502518494, -0.036058831976, 0.994767683237, 6.66652973132, -0.014009384709, 0.113490364026, -6.778070986444, 1.950749464668, -0.036058831976), ('join', 3, 0.006369426752, 7.294620748892, 7.169399750572, 0.032205387295, 0.006954910634, 6.912071291548, 0.020509941078, 1.002976094971, 6.678655458446, -0.001883657583, 0.106382978723, -6.785178371747, 1.963829787234, 0.020509941078, 6.896105644947, 0.004544294476, 1.000659399844, 6.667384165276, -0.013154950753, 0.106837606838, -6.784723743633, 1.961538461538, 0.004544294476), ('k', 4, 0.008492569002, 6.879583249613, 6.409492700347, 0.040497356543, 0.00874560188, 6.888337805358, -0.003223545112, 0.999532247491, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.957446808511, -0.003223545112, 6.884454913299, -0.007106437171, 0.998968820444, 6.66652973132, -0.014009384709, 0.109207708779, -6.782353641691, 1.959314775161, -0.007106437171), ('key', 3, 0.006369426752, 7.294620748892, 9.2314613596, 0.032205387295, 0.006954910634, 6.887020023457, -0.004541327013, 0.99934103075, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.004541327013, 6.857547315743, -0.034014034727, 0.995064393539, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.952991452991, -0.034014034727), ('ki', 8, 0.016985138004, 5.879583249613, 5.569880063435, 0.069221512566, 0.014948723624, 6.911329309735, 0.019767959265, 1.002868429701, 6.682046156411, 0.001507040382, 0.110638297872, -6.780923052598, 1.96170212766, 0.019767959265, 6.900077857658, 0.008516507187, 1.001235787763, 6.669663659895, -0.010875456134, 0.112311015119, -6.779250335351, 1.963282937365, 0.008516507187), ('label', 4, 0.008492569002, 6.879583249613, 8.142058741285, 0.040497356543, 0.00874560188, 6.886957570263, -0.004603780207, 0.99933196848, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.957446808511, -0.004603780207, 6.884148412038, -0.007412938432, 0.998924345579, 6.66652973132, -0.014009384709, 0.109207708779, -6.782353641691, 1.959314775161, -0.007412938432), ('len', 8, 0.016985138004, 5.879583249613, 7.271684342742, 0.069221512566, 0.014948723624, 6.889195979692, -0.002365370779, 0.999656772877, 6.682046156411, 0.001507040382, 0.110638297872, -6.780923052598, 1.957446808511, -0.002365370779, 6.902114313229, 0.010552962759, 1.001531287646, 6.669663659895, -0.010875456134, 0.105831533477, -6.785729816993, 1.965442764579, 0.010552962759), ('math', 6, 0.012738853503, 6.294620748892, 4.18326409271, 0.055580874201, 0.012002961166, 6.911781087916, 0.020219737446, 1.002933984973, 6.68109215425, 0.000553038221, 0.108510638298, -6.783050712172, 1.963829787234, 0.020219737446, 6.907664373765, 0.016103023295, 1.002336629172, 6.667022364246, -0.013516751783, 0.105376344086, -6.786185006384, 1.967741935484, 0.016103023295), ('max', 8, 0.016985138004, 5.879583249613, 7.331633943414, 0.069221512566, 0.014948723624, 6.890949830035, -0.000611520435, 0.999911265328, 6.682046156411, 0.001507040382, 0.110638297872, -6.780923052598, 1.957446808511, -0.000611520435, 6.864526730112, -0.027034620358, 0.996077141451, 6.669663659895, -0.010875456134, 0.112311015119, -6.779250335351, 1.95464362851, -0.027034620358), ('name', 6, 0.012738853503, 6.294620748892, 6.18176404693, 0.055580874201, 0.012002961166, 6.899855199765, 0.008293849295, 1.00120347899, 6.68109215425, 0.000553038221, 0.110638297872, -6.780923052598, 1.959574468085, 0.008293849295, 6.898293084868, 0.006731734397, 1.00097680831, 6.667022364246, -0.013516751783, 0.109677419355, -6.781883931115, 1.963440860215, 0.006731734397), ('open', 3, 0.006369426752, 7.294620748892, 9.301144247475, 0.032205387295, 0.006954910634, 6.884546510583, -0.007014839887, 0.998982111668, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.007014839887, 6.888526907266, -0.003034443204, 0.999559687123, 6.667384165276, -0.013154950753, 0.108974358974, -6.782586991496, 1.959401709402, -0.003034443204), ('os', 5, 0.010615711253, 6.557655154725, 4.637396154835, 0.04825286817, 0.010420442483, 6.888885734678, -0.002675615792, 0.999611754774, 6.680474081792, -6.5034237e-05, 0.110638297872, -6.780923052598, 1.959574468085, -0.002675615792, 6.919690192546, 0.028128842076, 1.00408163559, 6.666460508509, -0.01407860752, 0.105150214592, -6.786411135878, 1.969957081545, 0.028128842076), ('out', 3, 0.006369426752, 7.294620748892, 7.046049761168, 0.032205387295, 0.006954910634, 6.884763639724, -0.006797710747, 0.999013618192, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.006797710747, 6.886997478735, -0.004563871736, 0.999337759398, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.957264957265, -0.004563871736), ('out_dir', 4, 0.008492569002, 6.879583249613, 4.150699130643, 0.040497356543, 0.00874560188, 6.915986334244, 0.024424983774, 1.003544187236, 6.679698490352, -0.000840625677, 0.108510638298, -6.783050712172, 1.963829787234, 0.024424983774, 6.922333127516, 0.030771777046, 1.004465138665, 6.66652973132, -0.014009384709, 0.104925053533, -6.786636296937, 1.967880085653, 0.030771777046), ('p', 12, 0.025477707006, 5.294620748892, 3.665942226726, 0.093501947624, 0.020192202127, 6.893105719876, 0.001544369406, 1.000224095721, 6.683359532279, 0.00282041625, 0.110638297872, -6.780923052598, 1.957446808511, 0.001544369406, 6.918271577539, 0.026710227068, 1.003875787461, 6.679539369755, -0.000999746274, 0.104575163399, -6.786986187071, 1.97385620915, 0.026710227068), ('path', 9, 0.019108280255, 5.70965824817, 4.50428165385, 0.075623570382, 0.016331279268, 6.894404192021, 0.002842841551, 1.000412510519, 6.682430857406, 0.001891741376, 0.110638297872, -6.780923052598, 1.957446808511, 0.002842841551, 6.911135264652, 0.019573914182, 1.00284027279, 6.671618171492, -0.008920944537, 0.108225108225, -6.783336242245, 1.967532467532, 0.019573914182), ('payload', 6, 0.012738853503, 6.294620748892, 7.506292079751, 0.055580874201, 0.012002961166, 6.888279241521, -0.003282108949, 0.999523749586, 6.68109215425, 0.000553038221, 0.110638297872, -6.780923052598, 1.957446808511, -0.003282108949, 6.86504175665, -0.02651959382, 0.996151874376, 6.667022364246, -0.013516751783, 0.113978494624, -6.777582855847, 1.954838709677, -0.02651959382), ('payload_kg', 5, 0.010615711253, 6.557655154725, 4.539132654361, 0.04825286817, 0.010420442483, 6.898155374333, 0.006594023863, 1.000956825823, 6.680474081792, -6.5034237e-05, 0.110638297872, -6.780923052598, 1.959574468085, 0.006594023863, 6.885219247281, -0.006342103189, 0.999079729126, 6.666460508509, -0.01407860752, 0.111587982833, -6.779973367638, 1.959227467811, -0.006342103189), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, 6.78392464886, 0.032205387295, 0.006954910634, 6.895554578687, 0.003993228217, 1.000579437375, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.959574468085, 0.003993228217, 6.881219741736, -0.010341608734, 0.998499380879, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.957264957265, -0.010341608734), ('q', 6, 0.012738853503, 6.294620748892, 6.163389375862, 0.055580874201, 0.012002961166, 6.894245974725, 0.002684624254, 1.000389552399, 6.68109215425, 0.000553038221, 0.110638297872, -6.780923052598, 1.959574468085, 0.002684624254, 6.884435553559, -0.007125796911, 0.998966011249, 6.667022364246, -0.013516751783, 0.109677419355, -6.781883931115, 1.961290322581, -0.007125796911), ('qd', 6, 0.012738853503, 6.294620748892, 6.855169593563, 0.055580874201, 0.012002961166, 6.894914002881, 0.003352652411, 1.000486486623, 6.68109215425, 0.000553038221, 0.110638297872, -6.780923052598, 1.959574468085, 0.003352652411, 6.859172775998, -0.032388574472, 0.995300255947, 6.667022364246, -0.013516751783, 0.111827956989, -6.779733393481, 1.954838709677, -0.032388574472), ('qdes', 3, 0.006369426752, 7.294620748892, 8.267879699755, 0.032205387295, 0.006954910634, 6.888241371304, -0.003319979166, 0.999518254428, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.003319979166, 6.873142825826, -0.018418524644, 0.997327380008, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.955128205128, -0.018418524644), ('qq', 4, 0.008492569002, 6.879583249613, 7.074811398796, 0.040497356543, 0.00874560188, 6.915726056633, 0.024164706163, 1.003506419654, 6.679698490352, -0.000840625677, 0.106382978723, -6.785178371747, 1.965957446809, 0.024164706163, 6.881717352409, -0.009843998061, 0.998571586675, 6.66652973132, -0.014009384709, 0.111349036403, -6.780212314068, 1.957173447537, -0.009843998061), ('r', 18, 0.03821656051, 4.70965824817, 3.919734795641, 0.124757439597, 0.026941978229, 6.873715370142, -0.017845980328, 0.99741045905, 6.684648850409, 0.00410973438, 0.110638297872, -6.780923052598, 1.955319148936, -0.017845980328, 6.964446761382, 0.072885410912, 1.010576037447, 6.70263625353, 0.022097137501, 0.094922737307, -6.796638613163, 1.995584988962, 0.072885410912), ('rows', 18, 0.03821656051, 4.70965824817, 4.210310653818, 0.124757439597, 0.026941978229, 6.889205545185, -0.002355805285, 0.999658160877, 6.684648850409, 0.00410973438, 0.110638297872, -6.780923052598, 1.957446808511, -0.002355805285, 6.965446895866, 0.073885545396, 1.01072116196, 6.70263625353, 0.022097137501, 0.101545253863, -6.790016096607, 1.986754966887, 0.073885545396), ('run_step', 3, 0.006369426752, 7.294620748892, 9.033342448804, 0.032205387295, 0.006954910634, 6.898214725625, 0.006653375155, 1.000965437992, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.959574468085, 0.006653375155, 6.894339256555, 0.002777906084, 1.000403088058, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.959401709402, 0.002777906084), ('series', 3, 0.006369426752, 7.294620748892, 9.38602939366, 0.032205387295, 0.006954910634, 6.898619496256, 0.007058145785, 1.001024172234, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.959574468085, 0.007058145785, 6.883431480608, -0.008129869862, 0.998820315245, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.957264957265, -0.008129869862), ('sqrt', 3, 0.006369426752, 7.294620748892, 9.185574918275, 0.032205387295, 0.006954910634, 6.906061713581, 0.014500363111, 1.002104075169, 6.678655458446, -0.001883657583, 0.108510638298, -6.783050712172, 1.96170212766, 0.014500363111, 6.90645287441, 0.01489152394, 1.00216083456, 6.667384165276, -0.013154950753, 0.106837606838, -6.784723743633, 1.963675213675, 0.01489152394), ('ss', 3, 0.006369426752, 7.294620748892, 7.899231648414, 0.032205387295, 0.006954910634, 6.887745373743, -0.003815976727, 0.999446282702, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.003815976727, 6.873289346919, -0.018272003551, 0.997348640951, 6.667384165276, -0.013154950753, 0.111111111111, -6.780450239359, 1.955128205128, -0.018272003551), ('stats', 4, 0.008492569002, 6.879583249613, 9.204637780118, 0.040497356543, 0.00874560188, 6.885002669349, -0.006558681121, 0.999048302585, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.957446808511, -0.006558681121, 6.870110650888, -0.021450699583, 0.996887396267, 6.66652973132, -0.014009384709, 0.113490364026, -6.778070986444, 1.952890792291, -0.021450699583), ('sum', 7, 0.014861995754, 6.072228327555, 5.39155267129, 0.062553366486, 0.013508704919, 6.887522877261, -0.00403847321, 0.999413997351, 6.681606143442, 0.001067027413, 0.110638297872, -6.780923052598, 1.957446808511, -0.00403847321, 6.896946746646, 0.005385396176, 1.000781447904, 6.668113963956, -0.012425152073, 0.105603448276, -6.785957902194, 1.965517241379, 0.005385396176), ('t', 9, 0.019108280255, 5.70965824817, 6.549841062846, 0.075623570382, 0.016331279268, 6.888709389809, -0.002851960661, 0.999586166252, 6.682430857406, 0.001891741376, 0.110638297872, -6.780923052598, 1.957446808511, -0.002851960661, 6.885139561193, -0.006421789278, 0.999068166276, 6.671618171492, -0.008920944537, 0.11038961039, -6.781171740081, 1.963203463203, -0.006421789278), ('tau', 8, 0.016985138004, 5.879583249613, 7.255698806328, 0.069221512566, 0.014948723624, 6.890690811915, -0.000870538555, 0.999873680504, 6.682046156411, 0.001507040382, 0.110638297872, -6.780923052598, 1.957446808511, -0.000870538555, 6.869304427424, -0.022256923046, 0.996770409213, 6.669663659895, -0.010875456134, 0.112311015119, -6.779250335351, 1.956803455724, -0.022256923046), ('taus', 4, 0.008492569002, 6.879583249613, 9.829862402696, 0.040497356543, 0.00874560188, 6.888530515689, -0.003030834781, 0.999560210723, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.957446808511, -0.003030834781, 6.869628412271, -0.021932938199, 0.996817421034, 6.66652973132, -0.014009384709, 0.111349036403, -6.780212314068, 1.955032119914, -0.021932938199), ('tip', 3, 0.006369426752, 7.294620748892, 5.763051451241, 0.032205387295, 0.006954910634, 6.8868769466, -0.00468440387, 0.999320269583, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.00468440387, 6.886312628867, -0.005248721604, 0.999238384259, 6.667384165276, -0.013154950753, 0.108974358974, -6.782586991496, 1.959401709402, -0.005248721604), ('track', 4, 0.008492569002, 6.879583249613, 8.969012087719, 0.040497356543, 0.00874560188, 6.887342148624, -0.004219201846, 0.999387772722, 6.679698490352, -0.000840625677, 0.110638297872, -6.780923052598, 1.957446808511, -0.004219201846, 6.87185991529, -0.01970143518, 0.997141223276, 6.66652973132, -0.014009384709, 0.111349036403, -6.780212314068, 1.955032119914, -0.01970143518), ('w', 3, 0.006369426752, 7.294620748892, 6.742720024428, 0.032205387295, 0.006954910634, 6.884713625026, -0.006847725444, 0.999006360809, 6.678655458446, -0.001883657583, 0.110638297872, -6.780923052598, 1.957446808511, -0.006847725444, 6.888763923162, -0.002797427308, 0.999594079314, 6.667384165276, -0.013154950753, 0.108974358974, -6.782586991496, 1.959401709402, -0.002797427308), ('x', 18, 0.03821656051, 4.70965824817, 3.186968503605, 0.124757439597, 0.026941978229, 6.891488360493, -7.2989977e-05, 0.999989408789, 6.684648850409, 0.00410973438, 0.110638297872, -6.780923052598, 1.959574468085, -7.2989977e-05, 7.005266897146, 0.113705546676, 1.016499243189, 6.70263625353, 0.022097137501, 0.094922737307, -6.796638613163, 2.002207505519, 0.113705546676)], (63, (0.000229063484, -0.007289069884, -0.036834241552, 0.113705546676), (0.001903417078, -0.002365370779, -0.017845980328, 0.024424983774)), ((0, 26, 14, 6, 16, 1), ([], ['DT', 'INTEGRAL_CLAMP', 'KI_PID', 'abs', 'ax', 'bench', 'c', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'gazebo', 'inertia', 'key', 'max', 'payload', 'plant_coeffs', 'qd', 'qdes', 'ss', 'stats', 'tau', 'taus', 'track'], ['Q_START', 'T_END', 'ap', 'k', 'label', 'open', 'out', 'payload_kg', 'q', 'qq', 'series', 't', 'tip', 'w'], ['Q_STEP', 'join', 'ki', 'name', 'run_step', 'sum'], ['KD', 'KP', '_', 'args', 'axes', 'col', 'float', 'len', 'math', 'os', 'out_dir', 'p', 'path', 'r', 'rows', 'sqrt'], ['x']), [('r', 18, 0.072885410912, -0.017845980328), ('rows', 18, 0.073885545396, -0.002355805285), ('x', 18, 0.113705546676, -7.2989977e-05), ('_', 15, 0.052134090477, -0.005240849807), ('p', 12, 0.026710227068, 0.001544369406), ('axes', 9, 0.060750183587, -0.008554900592), ('col', 9, 0.068396741491, 0.001597349882), ('path', 9, 0.019573914182, 0.002842841551), ('t', 9, -0.006421789278, -0.002851960661), ('ki', 8, 0.008516507187, 0.019767959265)], [('INTEGRAL_CLAMP', 3, -0.01870491043, -0.004156959321), ('KD', 3, 0.010252015805, 0.02413895146), ('KI_PID', 3, -0.016455884085, 0.008526851514), ('KP', 3, 0.010252015805, 0.01177905065), ('T_END', 3, -0.007289069884, 0.007815693063), ('abs', 3, -0.018736569778, -0.003995061014), ('ax', 3, -0.029578944854, -0.01420410276), ('c', 3, -0.020016923643, -0.004756951182), ('default', 3, -0.019594128013, -0.004667612217), ('err', 3, -0.028251318196, -0.003463858425)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-ppm inventory")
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
