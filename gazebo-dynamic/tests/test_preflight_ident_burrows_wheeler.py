import ast,collections,math,os,unittest
# Distinct case-sensitively; Burrows-Wheeler transform/MTF/run-length profile.
# MTF run-length convention: zero-run length r charged ceil(log2(r+1))+1 bits,
# nonzero index j charged ceil(log2(j+1))+2 bits.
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
 R0=len(runs0); base=Bmtf0/N if N else 0.0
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
 M=N+1
 rl=[l for _,l in runs0]
 def runs_of(seq):
  r=[]
  for sym in seq:
   if r and r[-1][0]==sym: r[-1]=(sym,r[-1][1]+1)
   else: r.append((sym,1))
  return r
 oruns=runs_of(x)
 adjL=sum(1 for i in range(1,M) if L0[i]==L0[i-1])
 adjO=sum(1 for i in range(1,N) if x[i]==x[i-1])
 # LF mapping + inverse
 F=sorted(L0,key=lambda z:(0,"") if z==SENT else (1,z))
 occ=collections.Counter(); ranks=[]
 for sym in L0: ranks.append(occ[sym]); occ[sym]+=1
 starts={}; acc=0
 for sym in sorted(set(L0),key=lambda z:(0,"") if z==SENT else (1,z)):
  starts[sym]=acc; acc+=L0.count(sym)
 LF=[starts[L0[i]]+ranks[i] for i in range(M)]
 disp=[abs(LF[i]-i) for i in range(M)]
 recon=[]; row=primary0
 for _ in range(M):
  recon.append(L0[row]); row=LF[row]
 recon_ok=(list(reversed(recon))==x+[SENT])
 # MTF original
 lst=sorted(freq); mtf_orig=[]
 for sym in x:
  j=lst.index(sym); mtf_orig.append(j); lst.pop(j); lst.insert(0,sym)
 def mtf_summ(mtf):
  return (sum(mtf)/len(mtf) if mtf else 0.0,med7(sorted(mtf)) if mtf else 0.0,
   math.sqrt(sum((j-sum(mtf)/len(mtf))**2 for j in mtf)/len(mtf)) if mtf else 0.0,
   min(mtf) if mtf else 0,max(mtf) if mtf else 0,
   sum(1 for j in mtf if j==0),sum(1 for j in mtf if j==0)/len(mtf) if mtf else 0.0,
   sum(1 for j in mtf if j<=1)/len(mtf) if mtf else 0.0,
   sum(1 for j in mtf if j<=3)/len(mtf) if mtf else 0.0,
   sum(1 for j in mtf if j<=7)/len(mtf) if mtf else 0.0)
 HL=-sum((c/M)*math.log2(c/M) for c in collections.Counter(L0).values())
 Bbwt0=M*HL
 Hmtf=Bmtf0/M if M else 0.0
 # MTF run-length variant
 Brl=0; i=0
 while i<M:
  if mtf0[i]==0:
   r=0
   while i<M and mtf0[i]==0: r+=1; i+=1
   Brl+=math.ceil(math.log2(r+1))+1
  else:
   Brl+=math.ceil(math.log2(mtf0[i]+1))+2; i+=1
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  M,primary0,primary0/M if M else 0.0,R0,R0/M if M else 0.0,
  sum(rl)/R0 if R0 else 0.0,med7(sorted(rl)) if rl else 0.0,
  math.sqrt(sum((l-sum(rl)/R0)**2 for l in rl)/R0) if R0 else 0.0,
  min(rl) if rl else 0,max(rl) if rl else 0,
  adjL,adjL/(M-1) if M>1 else 0.0,
  len(oruns),adjO,adjO/(N-1) if N>1 else 0.0,
  R0-len(oruns),R0/len(oruns) if oruns else 0.0,
  1 if recon_ok else 0,
  sum(disp)/M if M else 0.0,med7(sorted(disp)) if disp else 0.0,
  min(disp) if disp else 0,max(disp) if disp else 0,
  sum(1 for i in range(M) if LF[i]==i),
  sum(1 for i in range(M) if LF[i]==i)/M if M else 0.0)
  +mtf_summ(mtf0)+mtf_summ(mtf_orig)
  +(HL,Bbwt0,Bbwt0/N if N else 0.0,(Bbwt0/N-Hbits) if N else 0.0,
   (Bbwt0/N)/Hbits if N and Hbits else 0.0,
   Hmtf,Bmtf0,base,base-Hbits,base/Hbits if Hbits else 0.0,
   Brl,Brl/N if N else 0.0,
   Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
   Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
   B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0)
 comp_rows=[tuple(r12(v) for v in (Bmtf0-Tx,Bmtf0/Tx if Tx else 0.0,Tx-Bmtf0)) for Tx in totals]
 dist=sorted(collections.Counter(rl).items())
 longest=sorted((sym,l) for sym,l in runs0 if l==max(rl)) if rl else []
 cw_top=(len(longest),longest[:10],L0[:10],L0[-10:])
 cw_bot=(runs0[:10],runs0[-10:],mtf0[:10],mtf0[-10:],
  sorted(collections.Counter(L0).values(),reverse=True),
  sorted(collections.Counter(mtf0).items()),
  sorted(collections.Counter(mtf_orig).items()))
 max_ids=mtf_orig[:10]; min_ids=mtf_orig[-10:]
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  Lk,pk,rk,mk,Bk=bwt(x[:k])
  row=[k,len(rk),len(rk)/(k+1),
   sum(1 for j in mk if j==0)/len(mk) if mk else 0.0,Bk/k if k else 0.0]
  row+=[len(rk)-prev,len(rk)/prev if prev else 0.0] if prev is not None else [0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=len(rk)
 merges=pref
 def var_row(seq,**kw):
  L2,p2,r2,m2,B2=bwt(seq,**kw)
  n=len(seq); M2=len(L2)
  return tuple(r12(v) for v in (len(r2),len(r2)/M2 if M2 else 0.0,
   sum(1 for j in m2 if j==0)/M2 if M2 else 0.0,
   B2/n if n else 0.0,len(r2)-R0,len(r2)/R0 if R0 else 0.0,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,p2))
 first_pos={}
 for i,tok in enumerate(x):
  if tok not in first_pos: first_pos[tok]=i
 rank={v:i for i,(v,_) in enumerate(sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])))}
 alpha_rank={v:i for i,v in enumerate(sorted(freq))}
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(list(reversed(x))),
  var_row([alpha_rank[t] for t in x]),
  var_row([rank[t] for t in x]),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<=2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10)),
  var_row(x,sentinel_first=False),
  var_row(x,use_sentinel=False),
  var_row(x,mtf_init=[SENT]+[v for v,_ in sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))]),
  var_row(x,mtf_init=[SENT]+sorted(freq,key=lambda v:(first_pos[v],v)))]
 dd=[tuple(r12(v) for v in (N/2,Bmtf0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Bmtf0/(2*N) if N else 0.0)),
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
 ent_comps=[Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
  ib=sum(1 for sym,l in runs0 if sym in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/R0) if R0 else 0.0,
   r12(sum(-math.log2(ps[v]) for v in ids_k)/len(ids_k)) if ids_k else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(1 for sym,l in runs0 if sym in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/R0) if R0 else 0.0,
  r12(sum(-math.log2(ps[v]) for v in ids_g)/len(ids_g)) if ids_g else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   L2,p2,r2,m2,B2=bwt(seq2)
   return Hb2,len(r2),B2/N2 if N2 else 0.0,len(r2)/(N2+1) if N2 else 0.0,len(r2)-R0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-R0),r12(Ho/R0) if R0 else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-base),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-R0),r12(Ht/R0) if R0 else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-base),r12(At),r12(Rt)))
  E.append((v,f,Ht-base,Ho-base))
 agg=(len(E),summ([e[2] for e in E]),summ([e[3] for e in E]))
 db=[sorted(e[0] for e in E if e[2]<-5),
  sorted(e[0] for e in E if -5<=e[2]<-1),
  sorted(e[0] for e in E if -1<=e[2]<0),
  sorted(e[0] for e in E if 0<=e[2]<1),
  sorted(e[0] for e in E if 1<=e[2]<5),
  sorted(e[0] for e in E if e[2]>=5)]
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 719, 71, 0.098748261474, 575, 0.799721835883, 1.250434782609, 1.0, 0.977963626339, 1, 18, 144, 0.200557103064, 695, 23, 0.032078103208, -120, 0.827338129496, 1, 214.289290681502, 191.0, 1, 698, 0, 0.0, 53.443671766342, 30.0, 56.707941577688, 0, 173, 144, 0.200278164117, 0.247566063978, 0.276773296245, 0.332406119611, 43.217270194986, 11.0, 56.158179230616, 0, 172, 23, 0.032033426184, 0.08217270195, 0.227019498607, 0.388579387187, 6.750906410946, 4853.901709470301, 6.760308787563, 0.015224985057, 1.002257197316, 6.226088121662, 4476.557359475274, 6.234759553587, -0.510324248919, 0.924341303405, 4627, 6.444289693593, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333), [(-1267.442640524726, 0.779344944198, 1267.442640524726), (-1267.442640524726, 0.779344944198, 1267.442640524726), (-393.442640524726, 0.919210956771, 393.442640524726), (-366.412810724123, 0.924341303405, 366.412810724123), (-368.412810724123, 0.923959736019, 368.412810724123), (-1787.442640524726, 0.714648365178, 1787.442640524726)], [(1, 494), (2, 55), (3, 13), (4, 7), (5, 1), (6, 3), (7, 1), (18, 1)], (1, [('append', 18)], ['main', 'parser', 'build_parser', 'TOOLS', 'items', 'COLOUR_GROUPS', 'minimum', 'subprocess', 'checks', 'checks'], ['robot_visual_colours', 'robot_visual_colours', 'str', 'is_file', 'ET', 'root', 'missing', 'colour', 'group', 'entries']), ([('main', 1), ('parser', 1), ('build_parser', 1), ('TOOLS', 1), ('items', 1), ('COLOUR_GROUPS', 1), ('minimum', 1), ('subprocess', 1), ('checks', 2), ('world', 1)], [('is_file', 1), ('robot_visual_colours', 2), ('str', 1), ('is_file', 1), ('ET', 1), ('root', 1), ('missing', 1), ('colour', 1), ('group', 1), ('entries', 1)], [105, 121, 46, 23, 96, 7, 111, 155, 60, 0], [173, 0, 13, 2, 149, 88, 8, 80, 46, 131], [43, 33, 23, 22, 21, 19, 14, 13, 13, 12, 12, 12, 10, 10, 10, 10, 10, 9, 8, 8, 8, 7, 7, 7, 7, 7, 7, 6, 6, 6, 6, 6, 5, 5, 5, 5, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], [(0, 144), (1, 34), (2, 16), (3, 5), (4, 19), (5, 9), (6, 7), (7, 5), (8, 6), (9, 5), (10, 2), (11, 6), (12, 5), (13, 11), (14, 4), (15, 9), (16, 7), (17, 6), (18, 5), (19, 4), (20, 6), (21, 8), (22, 2), (23, 3), (24, 2), (25, 8), (26, 7), (27, 5), (28, 4), (29, 3), (30, 7), (31, 1), (32, 3), (33, 2), (34, 2), (35, 3), (36, 6), (37, 4), (38, 5), (39, 2), (40, 2), (41, 2), (42, 2), (43, 2), (44, 3), (45, 5), (46, 6), (47, 2), (48, 1), (49, 3), (50, 2), (51, 5), (52, 3), (53, 2), (54, 3), (55, 4), (56, 1), (57, 5), (58, 7), (59, 4), (60, 3), (62, 2), (63, 4), (64, 3), (65, 5), (66, 2), (67, 4), (68, 2), (69, 4), (70, 3), (71, 1), (72, 3), (73, 2), (74, 1), (75, 5), (77, 2), (78, 1), (79, 1), (80, 5), (82, 4), (83, 1), (84, 2), (85, 2), (86, 2), (87, 1), (88, 1), (90, 2), (91, 2), (92, 1), (93, 1), (95, 1), (96, 5), (97, 2), (98, 4), (99, 2), (100, 1), (101, 3), (103, 1), (104, 1), (105, 5), (106, 2), (107, 2), (108, 1), (109, 2), (110, 4), (111, 1), (112, 1), (113, 1), (114, 4), (115, 1), (118, 1), (119, 3), (120, 4), (121, 1), (122, 1), (123, 4), (125, 3), (126, 2), (127, 3), (128, 3), (129, 2), (130, 1), (131, 4), (132, 4), (133, 1), (134, 2), (135, 3), (136, 3), (137, 3), (138, 7), (139, 3), (141, 1), (143, 2), (144, 4), (145, 7), (146, 2), (148, 2), (149, 3), (150, 2), (151, 3), (152, 5), (153, 1), (154, 1), (155, 5), (156, 2), (157, 1), (160, 7), (161, 2), (163, 5), (164, 4), (165, 3), (166, 1), (167, 3), (168, 1), (169, 2), (170, 4), (171, 4), (172, 7), (173, 5)], [(0, 23), (1, 36), (2, 45), (3, 59), (4, 36), (5, 26), (6, 38), (7, 16), (8, 38), (9, 16), (10, 20), (11, 14), (12, 6), (13, 5), (14, 9), (15, 11), (16, 8), (17, 3), (18, 8), (19, 5), (20, 7), (21, 4), (22, 3), (23, 1), (24, 1), (25, 1), (26, 2), (27, 1), (28, 11), (29, 5), (30, 2), (31, 1), (32, 3), (34, 2), (35, 4), (36, 3), (37, 6), (38, 8), (39, 5), (40, 1), (42, 5), (43, 1), (44, 2), (46, 1), (47, 4), (48, 1), (49, 3), (50, 2), (51, 2), (52, 2), (53, 1), (54, 4), (55, 4), (56, 4), (58, 1), (59, 3), (60, 1), (62, 2), (63, 1), (64, 1), (65, 4), (67, 1), (68, 1), (69, 4), (71, 1), (72, 2), (73, 1), (74, 2), (78, 2), (83, 1), (84, 3), (85, 3), (87, 1), (88, 1), (89, 1), (90, 3), (95, 1), (96, 1), (100, 1), (101, 2), (102, 1), (103, 4), (104, 1), (105, 1), (108, 1), (109, 2), (110, 1), (111, 4), (112, 1), (113, 2), (115, 1), (117, 1), (118, 4), (119, 1), (121, 1), (122, 2), (126, 1), (127, 2), (128, 2), (129, 2), (131, 1), (132, 2), (134, 2), (135, 2), (137, 6), (138, 1), (139, 3), (140, 2), (141, 1), (142, 2), (144, 1), (146, 1), (147, 3), (148, 2), (149, 4), (150, 3), (151, 2), (152, 2), (153, 1), (154, 1), (156, 2), (157, 4), (158, 4), (159, 2), (160, 2), (161, 2), (162, 5), (163, 6), (164, 5), (165, 5), (167, 3), (168, 4), (169, 5), (170, 1), (171, 9), (172, 8)]), [12, 22, 8, 16, 17, 20, 7, 8, 59, 10], [10, 55, 8, 4, 14, 13, 10, 140, 172, 36], [(1, 2, 1.0, 0.0, -0.0, 0, 0.0), (2, 3, 1.0, 0.0, 1.377443751082, 1, 1.5), (4, 5, 1.0, 0.0, 1.902410118609, 2, 1.666666666667), (8, 9, 1.0, 0.0, 2.721804688852, 4, 1.8), (16, 16, 0.941176470588, 0.058823529412, 2.951387862173, 7, 1.777777777778), (32, 30, 0.909090909091, 0.090909090909, 4.154850966703, 14, 1.875), (64, 49, 0.753846153846, 0.246153846154, 4.230075810838, 19, 1.633333333333), (128, 103, 0.798449612403, 0.201550387597, 4.842447306906, 54, 2.102040816327), (256, 201, 0.782101167315, 0.217898832685, 5.331176463303, 98, 1.95145631068), (718, 575, 0.799721835883, 0.200278164117, 6.234759553587, 374, 2.860696517413)], [(572, 0.795549374131, 0.204450625869, 6.272981681553, -3, 0.994782608696, 0.038222127967, 1.006130489498, 448), (579, 0.80528511822, 0.19471488178, 6.281331693812, 4, 1.006956521739, 0.046572140225, 1.007469757226, 90), (576, 0.801112656467, 0.198887343533, 6.305520653064, 1, 1.001739130435, 0.070761099477, 1.011349451229, 619), (564, 0.784422809458, 0.215577190542, 5.941361689923, -11, 0.980869565217, -0.293397863663, 0.952941591229, 109), (530, 0.781710914454, 0.218289085546, 5.961923834131, -45, 0.921739130435, -0.272835719455, 0.956239576344, 68), (536, 0.745479833102, 0.254520166898, 5.148469685518, -39, 0.932173913043, -1.086289868069, 0.825768763217, 195), (446, 0.620305980529, 0.379694019471, 4.696026322734, -129, 0.775652173913, -1.538733230853, 0.753200870438, 436), (554, 0.770514603616, 0.229485396384, 5.992394469259, -21, 0.96347826087, -0.242365084328, 0.961126795309, 263), (582, 0.809457579972, 0.190542420028, 6.304646739565, 7, 1.012173913043, 0.069887185978, 1.011209283274, 157), (575, 0.799721835883, 0.200278164117, 6.241964436283, 0, 1.0, 0.007204882697, 1.001155599127, 70), (574, 0.799442896936, 0.200557103064, 6.239800342025, -1, 0.998260869565, 0.005040788438, 1.000808497648, 70), (575, 0.799721835883, 0.200278164117, 6.26090065763, 0, 1.0, 0.026141104043, 1.004192800672, 71), (575, 0.799721835883, 0.200278164117, 6.223491081281, 0, 1.0, -0.011268472305, 0.998192637229, 71)], 0.6107434329284556, [], [(6.78859527121, 0.553835717623, 1.088830325029, 6.750906410946, 0.00582260844, 0.548013109183, 9), (6.776847977685, 0.542088424098, 1.086946163591, 6.739247754887, -0.005836047619, 0.547924471718, 9)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 6.047178188061, 3.65461191929, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.037646002508, 1.005581250524, 0.547970251427, 1.0878895564, 0.647800638229), (-6.707437799998, 0.005581250524, -6.197113551079, 0.006038084097, -115.419492064818), (0.491684999722, 1.072895313701, 1.002009248642, 1.160713374755, 8.460761711998), (1.254916197494, 1.186049014992, 1.765240446413, 1.283128873093, 21.594205480175), (0.0, 1.0, 0.510324248919, 1.081851472304, 0.0), (0.00278551532, 1.000412969713, 0.51310976424, 1.082298244195, 0.047932276526), (0.435776669888, 1.06460656126, 0.946100918808, 1.151746175723, 7.498708656262), (1.979150180781, 1.293421140305, 2.4894744297, 1.399289564947, 34.056597376985), (-1.472593310173, 0.781679019373, -0.962269061253, 0.845660597978, -25.339925161621), (-0.424755749412, 0.937027357725, 0.085568499507, 1.013724426543, -7.30906410325), (0.117028987895, 1.017350264477, 0.627353236815, 1.100621881473, 2.013798225568), (-0.149010983907, 0.977908208664, 0.361313265012, 1.057951435321, -2.564134411302), (0.152263316386, 1.022573969552, 0.662587565305, 1.106273154499, 2.620099531505), (0.121880812774, 1.018069577242, 0.632205061693, 1.101400071047, 2.097286910775), (0.0, 1.0, 0.510324248919, 1.081851472304, 0.0), (0.118854667432, 1.017620932654, 0.629178916351, 1.100914704239, 2.045213948088), (-0.288570643003, 0.957217634139, 0.221753605916, 1.035567306808, -4.965633380939), (0.228275469108, 1.03384323691, 0.738599718027, 1.118464827982, 3.928092884478), (-0.15750412887, 0.976649047887, 0.352820120049, 1.05658921038, -2.71028179379), (0.092653593457, 1.013736462907, 0.602977842376, 1.096712284924, 1.594354060915), (-0.014538473218, 0.99784458227, 0.495785775701, 1.079519630459, -0.250173500568), (-0.146929002471, 0.978216875168, 0.363395246448, 1.058285366633, -2.528308325846), (0.212411400053, 1.031491291476, 0.722735648972, 1.115920372351, 3.655108945308), (0.172801912976, 1.025618942334, 0.683126161895, 1.109567362787, 2.973521278643), (0.158849406816, 1.023550397811, 0.669173655735, 1.107329504848, 2.733430915973), (0.19707867481, 1.029218121017, 0.70740292373, 1.113461139543, 3.391268204292), (0.170808028319, 1.025323336718, 0.681132277238, 1.109247561415, 2.939211135014), (0.290845648221, 1.043119649323, 0.801169897141, 1.128500528409, 5.004780959279), (-6.686970240576, 0.008615691611, -6.176645991657, 0.009320898654, -115.067292703047), (0.232103237456, 1.03441072702, 0.742427486376, 1.119078767993, 3.99395992518), (-6.722930859202, 0.003284309573, -6.212606610283, 0.003553135147, -115.686091782503), (-5.324541704921, 0.210604069449, -4.814217456001, 0.227842322607, -91.623048529806), (-0.719959631908, 0.893261573468, -0.209635382988, 0.966376348408, -12.388840194979), (-6.658682846018, 0.012809471167, -6.148358597099, 0.013857945242, -114.580532063726)], [(82.884477207213, 1.772681749895, 114.843582524186, 2.524955218203), (82.131415982723, 1.765661416482, 114.090521299697, 2.514955663864), (83.17769237595, 1.775415217214, 115.136797692924, 2.528848687841), (200.55717355848, 2.869672983902, 232.516278875454, 4.08747694033), (144.275553475717, 2.344993548647, 176.234658792691, 3.340139140971), (66.731415982723, 1.622096549461, 98.690521299697, 2.310466132589), (66.731415982723, 1.622096549461, 98.690521299697, 2.310466132589), (106.674312918656, 1.994459970698, 138.63341823563, 2.840849526888), (98.764746985081, 1.920723880994, 130.723852302055, 2.735822031411), (89.051457875514, 1.830172773243, 121.010563192488, 2.606843723803), (76.208520857169, 1.710445854724, 108.167626174143, 2.436308258149), (-81.114733810244, 0.243816495264, -49.15562849327, 0.34728497207), (-100.81228135932, 0.060188196918, -68.853176042346, 0.0857302795), (-107.027636942068, 0.002246203559, -75.068531625094, 0.003199425615)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.071304347826, 9.487840033823), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.15652173913, 8.487840033823), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.11652173913, 7.902877533102), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.106086956522, 7.487840033823), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.053913043478, 7.165911938936), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.03652173913, 6.902877533102), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.053913043478, 6.680485111765), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.03652173913, 6.487840033823), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.015652173913, 6.317915032381), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.074782608696, 6.165911938936), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.27652173913, 5.316421763366)], [('Check', 33, 0.045961002786, 4.443445914465, 0.14155814241, 0.030277641617, 573, -2, 0.99652173913, 6.748264499571, 0.003180697065, 6.227988609491, -0.006770944096, 0.798050139276, -2, 569, -6, 0.989565217391, 6.788085771794, 0.043001969288, 6.381486938552, 0.146727384966, 0.82944606414, -6), ('FAIL', 19, 0.026462395543, 5.239912520379, 0.096112230094, 0.020557289099, 574, -1, 0.998260869565, 6.747130562041, 0.002046759535, 6.232474853878, -0.002284699709, 0.799442896936, -1, 567, -8, 0.986086956522, 6.747305510425, 0.002221707919, 6.253835251709, 0.019075698122, 0.81, -8), ('Optional', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.230956597001, -0.003802956586, 0.799442896936, -1, 572, -3, 0.994782608696, 6.734185324556, -0.01089847795, 6.236765285717, 0.00200573213, 0.798882681564, -3), ('PASS', 13, 0.018105849582, 5.787400315682, 0.072631981547, 0.015535136798, 575, 0, 1.0, 6.746341431773, 0.001257629266, 6.248146805804, 0.013387252218, 0.800835654596, 0, 565, -10, 0.982608695652, 6.736382627783, -0.008701174723, 6.249580050037, 0.01482049645, 0.800283286119, -10), ('Path', 12, 0.016713091922, 5.902877533102, 0.068382667174, 0.014626257835, 574, -1, 0.998260869565, 6.746173559913, 0.001089757407, 6.267496390801, 0.032736837214, 0.799442896936, -1, 565, -10, 0.982608695652, 6.735083262681, -0.010000539825, 6.218251294897, -0.01650825869, 0.799151343706, -10), ('WARN', 14, 0.019498607242, 5.680485111765, 0.076774054808, 0.016421078134, 575, 0, 1.0, 6.746496363775, 0.001412561269, 6.244736105701, 0.009976552115, 0.800835654596, 0, 567, -8, 0.986086956522, 6.737846384011, -0.007237418495, 6.227967866121, -0.006791687466, 0.804255319149, -8), ('action', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 577, 2, 1.00347826087, 6.74377371374, -0.001310088766, 6.263344758156, 0.028585204569, 0.803621169916, 2, 574, -1, 0.998260869565, 6.732862933377, -0.012220869129, 6.260220103106, 0.025460549519, 0.802797202797, -1), ('add_argument', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 574, -1, 0.998260869565, 6.74428212096, -0.000801681546, 6.256998354978, 0.022238801392, 0.799442896936, -1, 572, -3, 0.994782608696, 6.732050926176, -0.01303287633, 6.217712723716, -0.017046829871, 0.801120448179, -3), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 575, 0, 1.0, 6.74377371374, -0.001310088766, 6.240615727667, 0.00585617408, 0.800835654596, 0, 572, -3, 0.994782608696, 6.732862933377, -0.012220869129, 6.211213354136, -0.023546199451, 0.8, -3), ('append', 22, 0.030640668524, 5.028408415186, 0.106795816915, 0.022842384166, 576, 1, 1.001739130435, 6.747433012532, 0.002349210026, 6.245386367082, 0.010626813495, 0.802228412256, 1, 572, -3, 0.994782608696, 6.754449992292, 0.009366189786, 6.3367695859, 0.102010032313, 0.820659971306, -3), ('arg', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.247410526693, 0.012650973107, 0.799442896936, -1, 573, -2, 0.99652173913, 6.734185324556, -0.01089847795, 6.236898326583, 0.002138772996, 0.800279329609, -2), ('args', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 574, -1, 0.998260869565, 6.745024197634, -5.9604872e-05, 6.235418155334, 0.000658601748, 0.799442896936, -1, 566, -9, 0.984347826087, 6.731585511038, -0.013498291468, 6.212752175795, -0.022007377792, 0.794943820225, -9), ('argv', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.254541708125, 0.019782154538, 0.799442896936, -1, 572, -3, 0.994782608696, 6.734185324556, -0.01089847795, 6.221246604066, -0.01351294952, 0.798882681564, -3), ('attrib', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.229901704532, -0.004857849055, 0.800835654596, 0, 574, -1, 0.998260869565, 6.734185324556, -0.01089847795, 6.252495948277, 0.01773639469, 0.801675977654, -1), ('b', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 575, 0, 1.0, 6.745024197634, -5.9604872e-05, 6.237563855959, 0.002804302373, 0.800835654596, 0, 573, -2, 0.99652173913, 6.731585511038, -0.013498291468, 6.246282294433, 0.011522740847, 0.804775280899, -2), ('base', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.226411902377, -0.00834765121, 0.799442896936, -1, 572, -3, 0.994782608696, 6.734185324556, -0.01089847795, 6.213655762545, -0.021103791042, 0.798882681564, -3), ('bool', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 575, 0, 1.0, 6.74377371374, -0.001310088766, 6.229310241228, -0.005449312359, 0.800835654596, 0, 572, -3, 0.994782608696, 6.732862933377, -0.012220869129, 6.228789430345, -0.005970123242, 0.8, -3), ('c', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 576, 1, 1.001739130435, 6.744687273059, -0.000396529447, 6.245081245062, 0.010321691475, 0.802228412256, 1, 571, -4, 0.993043478261, 6.731647477201, -0.013436325305, 6.242839109516, 0.008079555929, 0.800841514727, -4), ('cand', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 573, -2, 0.99652173913, 6.74377371374, -0.001310088766, 6.231719322038, -0.003040231548, 0.798050139276, -2, 572, -3, 0.994782608696, 6.732862933377, -0.012220869129, 6.243278577879, 0.008519024292, 0.8, -3), ('candidates', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.21922590738, -0.015533646206, 0.799442896936, -1, 569, -6, 0.989565217391, 6.732862933377, -0.012220869129, 6.187430887164, -0.047328666423, 0.795804195804, -6), ('check', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 574, -1, 0.998260869565, 6.745788837085, 0.000705034578, 6.227290004208, -0.007469549379, 0.799442896936, -1, 565, -10, 0.982608695652, 6.733029712319, -0.012054090187, 6.231919745524, -0.002839808063, 0.796897038082, -10), ('checks', 43, 0.059888579387, 4.061575279121, 0.168602488154, 0.03606211289, 575, 0, 1.0, 6.748804313737, 0.003720511231, 6.243800664604, 0.009041111017, 0.800835654596, 0, 561, -14, 0.975652173913, 6.826936892481, 0.081853089975, 6.349214392134, 0.114454838548, 0.829881656805, -14), ('colour', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 574, -1, 0.998260869565, 6.745024197634, -5.9604872e-05, 6.233515924594, -0.001243628993, 0.799442896936, -1, 571, -4, 0.993043478261, 6.731585511038, -0.013498291468, 6.222848133269, -0.011911420317, 0.801966292135, -4), ('counts', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 574, -1, 0.998260869565, 6.745788837085, 0.000705034578, 6.237456620096, 0.002697066509, 0.799442896936, -1, 564, -11, 0.980869565217, 6.733029712319, -0.012054090187, 6.212232769997, -0.022526783589, 0.795486600846, -11), ('detail', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 574, -1, 0.998260869565, 6.745788837085, 0.000705034578, 6.226028388985, -0.008731164601, 0.799442896936, -1, 564, -11, 0.980869565217, 6.733029712319, -0.012054090187, 6.169458056351, -0.065301497235, 0.795486600846, -11), ('diffuse', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.227577866921, -0.007181686665, 0.799442896936, -1, 572, -3, 0.994782608696, 6.732862933377, -0.012220869129, 6.218014479405, -0.016745074182, 0.8, -3), ('exc', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.23209013105, -0.002669422537, 0.799442896936, -1, 570, -5, 0.991304347826, 6.732862933377, -0.012220869129, 6.236795801735, 0.002036248149, 0.797202797203, -5), ('expected', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 574, -1, 0.998260869565, 6.74428212096, -0.000801681546, 6.247203016783, 0.012443463197, 0.799442896936, -1, 568, -7, 0.987826086957, 6.732050926176, -0.01303287633, 6.22896332249, -0.005796231096, 0.795518207283, -7), ('failed', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 577, 2, 1.00347826087, 6.74428212096, -0.000801681546, 6.246220726113, 0.011461172526, 0.803621169916, 2, 570, -5, 0.991304347826, 6.732050926176, -0.01303287633, 6.232969333994, -0.001790219592, 0.798319327731, -5), ('found', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.212509796297, -0.022249757289, 0.799442896936, -1, 573, -2, 0.99652173913, 6.734185324556, -0.01089847795, 6.23132655513, -0.003432998456, 0.800279329609, -2), ('g', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 576, 1, 1.001739130435, 6.744687273059, -0.000396529447, 6.237182494597, 0.00242294101, 0.802228412256, 1, 572, -3, 0.994782608696, 6.731647477201, -0.013436325305, 6.253255190228, 0.018495636641, 0.802244039271, -3), ('get', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.239341319898, 0.004581766311, 0.799442896936, -1, 573, -2, 0.99652173913, 6.732862933377, -0.012220869129, 6.263756272522, 0.028996718935, 0.801398601399, -2), ('group', 13, 0.018105849582, 5.787400315682, 0.072631981547, 0.015535136798, 573, -2, 0.99652173913, 6.746341431773, 0.001257629266, 6.226740733078, -0.008018820509, 0.798050139276, -2, 561, -14, 0.975652173913, 6.736382627783, -0.008701174723, 6.221744756756, -0.01301479683, 0.794617563739, -14), ('help', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 575, 0, 1.0, 6.74428212096, -0.000801681546, 6.250830737253, 0.016071183667, 0.800835654596, 0, 574, -1, 0.998260869565, 6.732050926176, -0.01303287633, 6.246100109571, 0.011340555984, 0.803921568627, -1), ('hint', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 574, -1, 0.998260869565, 6.74428212096, -0.000801681546, 6.228350139913, -0.006409413674, 0.799442896936, -1, 569, -6, 0.989565217391, 6.732050926176, -0.01303287633, 6.230689714782, -0.004069838805, 0.796918767507, -6), ('is_file', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 575, 0, 1.0, 6.745788837085, 0.000705034578, 6.250129233541, 0.015369679955, 0.800835654596, 0, 570, -5, 0.991304347826, 6.733029712319, -0.012054090187, 6.239927309066, 0.00516775548, 0.80394922426, -5), ('join', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.235514202602, 0.000754649015, 0.799442896936, -1, 572, -3, 0.994782608696, 6.734185324556, -0.01089847795, 6.218392345578, -0.016367208009, 0.798882681564, -3), ('len', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.23363928571, -0.001120267877, 0.799442896936, -1, 572, -3, 0.994782608696, 6.732862933377, -0.012220869129, 6.221563367486, -0.013196186101, 0.8, -3), ('line', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.231811486074, -0.002948067513, 0.799442896936, -1, 570, -5, 0.991304347826, 6.734185324556, -0.01089847795, 6.218063269468, -0.016696284119, 0.796089385475, -5), ('lines', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 574, -1, 0.998260869565, 6.744687273059, -0.000396529447, 6.233084584462, -0.001674969125, 0.799442896936, -1, 571, -4, 0.993043478261, 6.731647477201, -0.013436325305, 6.215200644177, -0.019558909409, 0.800841514727, -4), ('link', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 573, -2, 0.99652173913, 6.745024197634, -5.9604872e-05, 6.214719272591, -0.020040280996, 0.798050139276, -2, 569, -6, 0.989565217391, 6.731585511038, -0.013498291468, 6.193137946245, -0.041621607342, 0.799157303371, -6), ('list', 12, 0.016713091922, 5.902877533102, 0.068382667174, 0.014626257835, 574, -1, 0.998260869565, 6.746173559913, 0.001089757407, 6.226613800291, -0.008145753296, 0.799442896936, -1, 572, -3, 0.994782608696, 6.735083262681, -0.010000539825, 6.259229521279, 0.024469967692, 0.809052333805, -3), ('m', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.236775478284, 0.002015924697, 0.799442896936, -1, 571, -4, 0.993043478261, 6.734185324556, -0.01089847795, 6.217472594013, -0.017286959574, 0.79748603352, -4), ('matched', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 574, -1, 0.998260869565, 6.744687273059, -0.000396529447, 6.229992142611, -0.004767410976, 0.799442896936, -1, 569, -6, 0.989565217391, 6.731647477201, -0.013436325305, 6.222206310292, -0.012553243295, 0.798036465638, -6), ('minimum', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 573, -2, 0.99652173913, 6.74308999687, -0.001993805636, 6.237518070914, 0.002758517328, 0.798050139276, -2, 571, -4, 0.993043478261, 6.734185324556, -0.01089847795, 6.217068079633, -0.017691473954, 0.79748603352, -4), ('missing', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.242053624602, 0.007294071015, 0.799442896936, -1, 571, -4, 0.993043478261, 6.732862933377, -0.012220869129, 6.226490093208, -0.008269460378, 0.798601398601, -4), ('model', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.240770873158, 0.006011319571, 0.800835654596, 0, 573, -2, 0.99652173913, 6.734185324556, -0.01089847795, 6.239949572265, 0.005190018679, 0.800279329609, -2), ('name', 12, 0.016713091922, 5.902877533102, 0.068382667174, 0.014626257835, 574, -1, 0.998260869565, 6.746173559913, 0.001089757407, 6.226702666855, -0.008056886732, 0.799442896936, -1, 565, -10, 0.982608695652, 6.735083262681, -0.010000539825, 6.205958228913, -0.028801324674, 0.799151343706, -10), ('ok', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 574, -1, 0.998260869565, 6.74428212096, -0.000801681546, 6.221662061583, -0.013097492004, 0.799442896936, -1, 570, -5, 0.991304347826, 6.732050926176, -0.01303287633, 6.218035286501, -0.016724267086, 0.798319327731, -5), ('os', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.224675263597, -0.01008428999, 0.799442896936, -1, 572, -3, 0.994782608696, 6.734185324556, -0.01089847795, 6.223163589294, -0.011595964293, 0.798882681564, -3), ('p', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.247647784687, 0.0128882311, 0.799442896936, -1, 571, -4, 0.993043478261, 6.732862933377, -0.012220869129, 6.245265556588, 0.010506003001, 0.798601398601, -4), ('parser', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 574, -1, 0.998260869565, 6.745024197634, -5.9604872e-05, 6.21801150128, -0.016748052307, 0.799442896936, -1, 571, -4, 0.993043478261, 6.731585511038, -0.013498291468, 6.2356358013, 0.000876247713, 0.801966292135, -4), ('path', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 575, 0, 1.0, 6.745788837085, 0.000705034578, 6.219095253684, -0.015664299903, 0.800835654596, 0, 568, -7, 0.987826086957, 6.733029712319, -0.012054090187, 6.250670434357, 0.01591088077, 0.801128349788, -7), ('plugin', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.254457409301, 0.019697855714, 0.799442896936, -1, 572, -3, 0.994782608696, 6.732862933377, -0.012220869129, 6.257678953089, 0.022919399502, 0.8, -3), ('print', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.223326595304, -0.011432958283, 0.799442896936, -1, 572, -3, 0.994782608696, 6.734185324556, -0.01089847795, 6.218373699596, -0.016385853991, 0.798882681564, -3), ('proc', 8, 0.011142061281, 6.487840033823, 0.050106161865, 0.01071712574, 575, 0, 1.0, 6.745312630125, 0.000228827618, 6.221251342156, -0.013508211431, 0.800835654596, 0, 570, -5, 0.991304347826, 6.731817504412, -0.013266298094, 6.255316344197, 0.020556790611, 0.801687763713, -5), ('r', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 575, 0, 1.0, 6.745024197634, -5.9604872e-05, 6.235530328154, 0.000770774568, 0.800835654596, 0, 575, 0, 1.0, 6.731585511038, -0.013498291468, 6.268543913482, 0.033784359896, 0.807584269663, 0), ('readme', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.230244365765, -0.004515187821, 0.800835654596, 0, 573, -2, 0.99652173913, 6.734185324556, -0.01089847795, 6.23479008364, 3.0530053e-05, 0.800279329609, -2), ('rel', 9, 0.012534818942, 6.317915032381, 0.054893043072, 0.011740984002, 574, -1, 0.998260869565, 6.745564805114, 0.000481002608, 6.23565110247, 0.000891548884, 0.799442896936, -1, 571, -4, 0.993043478261, 6.732308038576, -0.01277576393, 6.215670019013, -0.019089534574, 0.804225352113, -4), ('returncode', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 575, 0, 1.0, 6.74377371374, -0.001310088766, 6.245818331991, 0.011058778404, 0.800835654596, 0, 573, -2, 0.99652173913, 6.732862933377, -0.012220869129, 6.269492194974, 0.034732641388, 0.801398601399, -2), ('rgb', 8, 0.011142061281, 6.487840033823, 0.050106161865, 0.01071712574, 575, 0, 1.0, 6.745312630125, 0.000228827618, 6.219243872822, -0.015515680765, 0.800835654596, 0, 567, -8, 0.986086956522, 6.731817504412, -0.013266298094, 6.21754353798, -0.017216015607, 0.79746835443, -8), ('root', 23, 0.032033426184, 4.964278077766, 0.110226229975, 0.023576109655, 574, -1, 0.998260869565, 6.74752450437, 0.002440701863, 6.236204171504, 0.001444617918, 0.799442896936, -1, 557, -18, 0.968695652174, 6.757046075386, 0.01196227288, 6.259959695889, 0.025200142302, 0.800287356322, -18), ('run', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 576, 1, 1.001739130435, 6.74377371374, -0.001310088766, 6.256270364267, 0.02151081068, 0.802228412256, 1, 573, -2, 0.99652173913, 6.732862933377, -0.012220869129, 6.258099269697, 0.02333971611, 0.801398601399, -2), ('s', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 576, 1, 1.001739130435, 6.744687273059, -0.000396529447, 6.251686647574, 0.016927093987, 0.802228412256, 1, 572, -3, 0.994782608696, 6.731647477201, -0.013436325305, 6.25446157678, 0.019702023193, 0.802244039271, -3), ('shutil', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.238419055474, 0.003659501887, 0.800835654596, 0, 574, -1, 0.998260869565, 6.734185324556, -0.01089847795, 6.243894110056, 0.009134556469, 0.801675977654, -1), ('spec', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.255996568755, 0.021237015169, 0.799442896936, -1, 571, -4, 0.993043478261, 6.732862933377, -0.012220869129, 6.241696592184, 0.006937038597, 0.798601398601, -4), ('st_size', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.238963489959, 0.004203936372, 0.800835654596, 0, 574, -1, 0.998260869565, 6.734185324556, -0.01089847795, 6.255761797225, 0.021002243638, 0.801675977654, -1), ('stat', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.251575951705, 0.016816398118, 0.800835654596, 0, 574, -1, 0.998260869565, 6.734185324556, -0.01089847795, 6.258698672008, 0.023939118422, 0.801675977654, -1), ('status', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 574, -1, 0.998260869565, 6.74428212096, -0.000801681546, 6.234075957072, -0.000683596515, 0.799442896936, -1, 571, -4, 0.993043478261, 6.732050926176, -0.01303287633, 6.246180803738, 0.011421250152, 0.799719887955, -4), ('str', 21, 0.029247910864, 5.095522611044, 0.103302074872, 0.022095113344, 574, -1, 0.998260869565, 6.747337160717, 0.002253358211, 6.234048996341, -0.000710557246, 0.799442896936, -1, 557, -18, 0.968695652174, 6.751958449588, 0.006874647082, 6.259512116713, 0.024752563126, 0.797994269341, -18), ('strict', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 573, -2, 0.99652173913, 6.74377371374, -0.001310088766, 6.232151253989, -0.002608299598, 0.798050139276, -2, 570, -5, 0.991304347826, 6.732862933377, -0.012220869129, 6.238686872986, 0.003927319399, 0.797202797203, -5), ('subprocess', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 576, 1, 1.001739130435, 6.74377371374, -0.001310088766, 6.252708793244, 0.017949239657, 0.802228412256, 1, 572, -3, 0.994782608696, 6.732862933377, -0.012220869129, 6.247854985569, 0.013095431982, 0.8, -3), ('tail', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.237575464002, 0.002815910415, 0.799442896936, -1, 573, -2, 0.99652173913, 6.734185324556, -0.01089847795, 6.259262051628, 0.024502498042, 0.800279329609, -2), ('text', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 573, -2, 0.99652173913, 6.74428212096, -0.000801681546, 6.230049880099, -0.004709673488, 0.798050139276, -2, 570, -5, 0.991304347826, 6.732050926176, -0.01303287633, 6.245863829661, 0.011104276074, 0.798319327731, -5), ('tool', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 574, -1, 0.998260869565, 6.74377371374, -0.001310088766, 6.22638354804, -0.008376005546, 0.799442896936, -1, 572, -3, 0.994782608696, 6.732862933377, -0.012220869129, 6.224485341729, -0.010274211857, 0.8, -3), ('tuple', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.245844743814, 0.011085190227, 0.800835654596, 0, 574, -1, 0.998260869565, 6.734185324556, -0.01089847795, 6.242350193238, 0.007590639651, 0.801675977654, -1), ('validator', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.235479992457, 0.00072043887, 0.799442896936, -1, 573, -2, 0.99652173913, 6.734185324556, -0.01089847795, 6.233803586451, -0.000955967136, 0.800279329609, -2), ('visual', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.233252882215, -0.001506671372, 0.799442896936, -1, 572, -3, 0.994782608696, 6.734185324556, -0.01089847795, 6.226452759903, -0.008306793684, 0.798882681564, -3), ('visuals', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.248335558797, 0.013576005211, 0.799442896936, -1, 574, -1, 0.998260869565, 6.734185324556, -0.01089847795, 6.259100377864, 0.024340824278, 0.801675977654, -1), ('w', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.240213973853, 0.005454420266, 0.800835654596, 0, 573, -2, 0.99652173913, 6.734185324556, -0.01089847795, 6.227223850626, -0.00753570296, 0.800279329609, -2), ('which', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 575, 0, 1.0, 6.74308999687, -0.001993805636, 6.237905368742, 0.003145815156, 0.800835654596, 0, 574, -1, 0.998260869565, 6.734185324556, -0.01089847795, 6.243268436125, 0.008508882538, 0.801675977654, -1), ('world', 8, 0.011142061281, 6.487840033823, 0.050106161865, 0.01071712574, 575, 0, 1.0, 6.745312630125, 0.000228827618, 6.231690892638, -0.003068660949, 0.800835654596, 0, 569, -6, 0.989565217391, 6.731817504412, -0.013266298094, 6.232913515429, -0.001846038158, 0.800281293952, -6), ('wrong', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 574, -1, 0.998260869565, 6.74308999687, -0.001993805636, 6.220262427583, -0.014497126003, 0.799442896936, -1, 573, -2, 0.99652173913, 6.734185324556, -0.01089847795, 6.232252508198, -0.002507045389, 0.800279329609, -2)], (83, (564.114638036775, 565.765240446413, 550.765240446413, 568.765240446413), (568.17487900063, 567.765240446413, 566.765240446413, 570.765240446413)), ((0, 0, 0, 0, 0, 83), ([], [], [], [], [], ['Check', 'FAIL', 'Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'append', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'checks', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'root', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'str', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong']), [('checks', 43, 554.765240446413, 568.765240446413), ('Check', 33, 562.765240446413, 566.765240446413), ('root', 23, 550.765240446413, 567.765240446413), ('append', 22, 565.765240446413, 569.765240446413), ('str', 21, 550.765240446413, 567.765240446413), ('FAIL', 19, 560.765240446413, 567.765240446413), ('WARN', 14, 560.765240446413, 568.765240446413), ('PASS', 13, 558.765240446413, 568.765240446413), ('group', 13, 554.765240446413, 566.765240446413), ('Path', 12, 558.765240446413, 567.765240446413)], [('Optional', 3, 565.765240446413, 567.765240446413), ('arg', 3, 566.765240446413, 567.765240446413), ('argv', 3, 565.765240446413, 567.765240446413), ('attrib', 3, 567.765240446413, 568.765240446413), ('base', 3, 565.765240446413, 567.765240446413), ('found', 3, 566.765240446413, 567.765240446413), ('join', 3, 565.765240446413, 567.765240446413), ('line', 3, 563.765240446413, 567.765240446413), ('m', 3, 564.765240446413, 567.765240446413), ('minimum', 3, 564.765240446413, 566.765240446413)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-burrows-wheeler inventory")
 if any("identifier-burrows-wheeler" in t for t in md_texts): p.append("md identifier-burrows-wheeler anchor divergence")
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
  self.assertTrue(problems(src,["identifier-burrows-wheeler"]))
if __name__=="__main__": unittest.main()
