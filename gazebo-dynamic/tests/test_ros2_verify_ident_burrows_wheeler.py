import ast,collections,math,os,unittest
# Distinct case-sensitively; Burrows-Wheeler transform/MTF/run-length profile.
# MTF run-length convention: zero-run length r charged ceil(log2(r+1))+1 bits,
# nonzero index j charged ceil(log2(j+1))+2 bits.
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 357, 7, 0.019607843137, 316, 0.885154061625, 1.129746835443, 1.0, 0.469582294007, 1, 5, 41, 0.115168539326, 348, 8, 0.022535211268, -32, 0.908045977011, 1, 110.43137254902, 83.0, 1, 333, 0, 0.0, 36.6918767507, 30.0, 32.877248416262, 0, 100, 41, 0.114845938375, 0.170868347339, 0.238095238095, 0.296918767507, 30.205056179775, 13.0, 32.975136654097, 0, 99, 8, 0.022471910112, 0.092696629213, 0.219101123596, 0.35393258427, 6.074688480582, 2168.663787567829, 6.091752212269, 0.027866440546, 1.004595475838, 5.985438582822, 2136.801574067416, 6.002251612549, -0.061634159174, 0.989835864082, 2320, 6.516853932584, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798), [(-355.198425932584, 0.857464516078, 355.198425932584), (-711.198425932584, 0.750281451569, 711.198425932584), (-39.198425932584, 0.981986017494, 39.198425932584), (-21.941760666062, 0.989835864082, 21.941760666062), (-23.941760666062, 0.988919664691, 23.941760666062), (-683.198425932584, 0.757731054634, 683.198425932584)], [(1, 287), (2, 21), (3, 5), (4, 2), (5, 1)], (1, [('read', 5)], ['main', 'parser', 'EXPECTED_SUBSCRIBE', 'documented', 'published', 'sorted', 'sorted', '\x00sentinel', 'EXPECTED_PUBLISH', 'subscribed'], ['append', 'append', 'errors', 'append', 'append', 'cases', 'check', 'target', 'base', 'rel']), ([('main', 1), ('parser', 1), ('EXPECTED_SUBSCRIBE', 1), ('documented', 1), ('published', 1), ('sorted', 2), ('\x00sentinel', 1), ('EXPECTED_PUBLISH', 1), ('subscribed', 1), ('sorted', 1)], [('errors', 1), ('warning', 1), ('append', 2), ('errors', 1), ('append', 2), ('cases', 1), ('check', 1), ('target', 1), ('base', 1), ('rel', 1)], [51, 60, 5, 33, 65, 83, 0, 6, 8, 86], [3, 0, 2, 1, 0, 76, 43, 46, 53, 24], [23, 16, 16, 15, 13, 13, 11, 9, 9, 8, 8, 7, 7, 6, 5, 5, 5, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], [(0, 41), (1, 20), (2, 15), (3, 9), (4, 7), (5, 7), (6, 2), (7, 5), (8, 3), (9, 6), (10, 7), (11, 4), (12, 2), (13, 5), (14, 4), (15, 3), (16, 3), (18, 3), (19, 1), (20, 3), (22, 5), (23, 1), (24, 5), (25, 2), (26, 7), (27, 2), (28, 3), (29, 3), (30, 2), (31, 1), (32, 3), (33, 3), (34, 4), (35, 2), (36, 1), (37, 3), (38, 4), (39, 3), (40, 3), (41, 4), (43, 3), (44, 2), (45, 6), (46, 4), (47, 4), (48, 1), (49, 1), (50, 4), (51, 4), (52, 3), (53, 2), (54, 3), (55, 2), (57, 2), (58, 1), (59, 5), (60, 4), (62, 1), (63, 1), (64, 5), (65, 3), (66, 2), (67, 5), (69, 4), (70, 5), (72, 1), (73, 2), (75, 3), (76, 3), (77, 2), (78, 3), (79, 2), (80, 1), (81, 1), (83, 2), (84, 2), (85, 1), (86, 4), (87, 2), (88, 1), (89, 1), (90, 3), (91, 6), (92, 3), (93, 1), (94, 1), (95, 4), (96, 3), (97, 3), (98, 6), (99, 5), (100, 3)], [(0, 8), (1, 25), (2, 21), (3, 24), (4, 21), (5, 12), (6, 7), (7, 8), (8, 14), (9, 7), (10, 5), (11, 4), (12, 17), (13, 9), (14, 6), (15, 2), (16, 2), (17, 5), (18, 2), (19, 1), (20, 4), (21, 12), (22, 3), (23, 2), (24, 4), (25, 2), (26, 3), (27, 1), (28, 3), (29, 1), (30, 2), (31, 2), (32, 5), (34, 2), (35, 1), (36, 1), (37, 1), (38, 1), (40, 2), (44, 1), (45, 3), (46, 1), (47, 1), (49, 3), (51, 2), (52, 1), (53, 4), (54, 1), (56, 1), (58, 1), (61, 1), (62, 3), (66, 3), (67, 3), (69, 3), (70, 1), (71, 1), (73, 1), (74, 2), (75, 3), (77, 2), (78, 1), (79, 1), (80, 1), (81, 1), (82, 4), (83, 1), (84, 5), (85, 2), (86, 5), (87, 4), (88, 3), (89, 3), (90, 3), (91, 1), (92, 4), (93, 6), (94, 1), (95, 2), (96, 2), (97, 5), (98, 4), (99, 3)]), [2, 2, 1, 7, 8, 8, 67, 74, 10, 70], [10, 97, 1, 3, 2, 1, 97, 98, 99, 32], [(1, 2, 1.0, 0.0, -0.0, 0, 0.0), (2, 3, 1.0, 0.0, 1.377443751082, 1, 1.5), (4, 5, 1.0, 0.0, 1.213688243068, 2, 1.666666666667), (8, 9, 1.0, 0.0, 2.127443751082, 4, 1.8), (16, 17, 1.0, 0.0, 3.420748799943, 8, 1.888888888889), (32, 29, 0.878787878788, 0.121212121212, 4.068760732261, 12, 1.705882352941), (64, 58, 0.892307692308, 0.107692307692, 4.263542600358, 29, 2.0), (128, 106, 0.821705426357, 0.178294573643, 4.724620759027, 48, 1.827586206897), (256, 225, 0.875486381323, 0.124513618677, 5.593026021642, 119, 2.122641509434), (356, 316, 0.885154061625, 0.114845938375, 6.002251612549, 91, 1.404444444444)], [(311, 0.871148459384, 0.128851540616, 6.01515581309, -5, 0.98417721519, 0.012904200541, 1.002149893302, 164), (316, 0.885154061625, 0.114845938375, 6.040551486876, 0, 1.0, 0.038299874327, 1.006380917829, 38), (309, 0.865546218487, 0.134453781513, 5.932540329497, -7, 0.977848101266, -0.069711283051, 0.988385811267, 120), (311, 0.871148459384, 0.128851540616, 5.542487534248, -5, 0.98417721519, -0.459764078301, 0.923401398678, 38), (281, 0.864615384615, 0.135384615385, 5.516927217265, -35, 0.889240506329, -0.485324395284, 0.919142943913, 6), (294, 0.823529411765, 0.176470588235, 4.872231121141, -22, 0.930379746835, -1.130020491408, 0.811733901817, 85), (249, 0.697478991597, 0.302521008403, 4.680188800372, -67, 0.787974683544, -1.322062812177, 0.779738855097, 192), (315, 0.882352941176, 0.117647058824, 5.893755216091, -1, 0.996835443038, -0.108496396458, 0.981924050596, 98), (313, 0.87675070028, 0.12324929972, 6.001137401563, -3, 0.990506329114, -0.001114210986, 0.999814367831, 44), (316, 0.885154061625, 0.114845938375, 5.997357194996, 0, 1.0, -0.004894417553, 0.999184569747, 6), (315, 0.884831460674, 0.115168539326, 6.012260953959, -1, 0.996835443038, 0.01000934141, 1.001667597771, 6), (316, 0.885154061625, 0.114845938375, 5.99590961134, 0, 1.0, -0.006342001209, 0.998943396309, 7), (316, 0.885154061625, 0.114845938375, 6.085116657174, 0, 1.0, 0.082865044625, 1.013805659938, 7)], 0.5979897507806657, [], [(6.12324929972, 0.120997687171, 1.020158716259, 6.074688480582, 0.010802708859, 0.110194978312, 8), (6.101408450704, 0.099156838155, 1.016519940275, 6.053033618081, -0.010852153643, 0.110008991798, 8)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 5.490660250503, 3.383035954564, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.048473778839, 1.007993847619, 0.110107938013, 1.018344438907, 0.649028761547), (-6.015411992885, 0.007993847619, -5.95377783371, 0.008075932495, -80.542006203878), (0.458586138389, 1.075625787763, 0.520220297563, 1.086670858062, 6.140135978523), (0.936114228277, 1.154375307108, 0.997748387451, 1.166229017352, 12.533890957192), (-0.0, 1.0, 0.061634159174, 1.010268506413, -0.0), (0.005617977528, 1.000926464933, 0.067252136702, 1.011204484757, 0.075220646808), (0.478011526451, 1.078829243235, 0.539645685626, 1.089907208238, 6.400227843829), (1.857462542883, 1.306315556197, 1.919096702058, 1.319729465863, 24.870077033685), (-1.183196576925, 0.804878155449, -1.121562417751, 0.81314305195, -15.842144503458), (-0.552504742093, 0.908886024095, -0.490870582919, 0.918218926062, -7.397638003508), (0.209358937095, 1.034525541044, 0.270993096269, 1.045148573196, 2.803164410067), (-0.200160245632, 0.96699142214, -0.138526086458, 0.976920979759, -2.68000059922), (0.185427390534, 1.030578971556, 0.247061549708, 1.041161478335, 2.48273834883), (0.105689165948, 1.017429280486, 0.167323325122, 1.027876759577, 1.415101321329), (0.0, 1.0, 0.061634159174, 1.010268506413, 0.0), (0.132422115864, 1.021837831524, 0.194056275038, 1.03233057985, 1.773036142836), (-0.386176480156, 0.936315343875, -0.324542320982, 0.945929903987, -5.170623142241), (0.323094682086, 1.05328178898, 0.38472884126, 1.064097419784, 4.326003592074), (-0.179917979484, 0.970329589597, -0.118283820309, 0.98029342521, -2.408971328464), (0.068375938267, 1.011275927819, 0.130010097441, 1.021660221169, 0.915504249847), (-0.03606102124, 0.994053149647, 0.025573137935, 1.004260590789, -0.482830934911), (-0.165055669796, 0.972780544356, -0.103421510621, 0.982769547614, -2.209975774957), (0.194371837518, 1.03205400709, 0.256005996692, 1.04265166028, 2.602498010404), (0.20059945091, 1.033081007536, 0.262233610084, 1.043689206486, 2.685881239524), (0.182542676731, 1.030103251216, 0.244176835905, 1.040680873057, 2.444114122042), (0.286619376895, 1.047266618747, 0.34825353607, 1.058020482737, 3.837625695358), (0.23295597089, 1.038416945777, 0.294590130065, 1.049079936844, 3.119111587846), (0.300947414782, 1.049629466338, 0.362581573957, 1.060407593244, 4.029467736727), (-5.989199129604, 0.012316630776, -5.92756497043, 0.012443104178, -80.191034965426), (0.283846761709, 1.046809384674, 0.345480920883, 1.057558553554, 3.80050238779), (-6.032763373653, 0.005132418261, -5.971129214479, 0.005185120531, -80.774328614906), (-4.652313128904, 0.232783514723, -4.59067896973, 0.235173853736, -62.291100482196), (-0.529216437397, 0.912726516079, -0.467582278222, 0.922098854163, -7.085824484574), (-5.970677946048, 0.015370973198, -5.909043786874, 0.015528810135, -79.94304974302)], [(55.363120125424, 1.827578215845, 58.160906850699, 1.907346968511), (53.768917226873, 1.803747774434, 56.566703952149, 1.882476394005), (64.253372458864, 1.960471361098, 67.051159184139, 2.046040533327), (114.682513718101, 2.71429554325, 117.480300443377, 2.832767063635), (80.511444023072, 2.203500038451, 83.309230748347, 2.299676742705), (54.102250560206, 1.808730503093, 56.900037285482, 1.887676605038), (54.102250560206, 1.808730503093, 56.900037285482, 1.887676605038), (65.012362919757, 1.971816891662, 67.810149645032, 2.057881265033), (74.026225872756, 2.106557791445, 76.824012598031, 2.198503233772), (48.870747454563, 1.730529021736, 51.668534179839, 1.806061844528), (42.978793770083, 1.642455002298, 45.776580495358, 1.714143636857), (-50.046486925309, 0.251895805996, -47.248700200034, 0.262890363752), (-61.597760039762, 0.079225227222, -58.799973314486, 0.082683190061), (-66.616850563389, 0.004198928645, -63.819063838114, 0.004382200309)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.101265822785, 8.475733430966), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.136075949367, 7.475733430966), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.120253164557, 6.890770930245), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.126582278481, 6.475733430966), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.104430379747, 6.153805336079), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.006329113924, 5.890770930245), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.034810126582, 5.668378508909), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.037974683544, 5.475733430966), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.044303797468, 5.305808429524), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.284810126582, 4.57705291574)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 315, -1, 0.996835443038, 6.063201619417, -0.000684152306, 5.982936662596, -0.019314949953, 0.884831460674, -1, 314, -2, 0.993670886076, 6.042198655586, -0.021687116137, 6.036161320364, 0.033909707815, 0.892045454545, -2), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 315, -1, 0.996835443038, 6.062174780046, -0.001710991677, 5.993769188191, -0.008482424358, 0.884831460674, -1, 313, -3, 0.990506329114, 6.042903872357, -0.020981899366, 5.979303837155, -0.022947775394, 0.886685552408, -3), ('Path', 8, 0.022471910112, 5.475733430966, 0.085291891892, 0.020292300035, 316, 0, 1.0, 6.065282957646, 0.001397185922, 6.013733837252, 0.011482224703, 0.887640449438, 0, 311, -5, 0.98417721519, 6.044616580071, -0.019269191652, 6.074987798514, 0.072736185965, 0.89111747851, -5), ('REQUIRED', 11, 0.030898876404, 5.016301812329, 0.107436488872, 0.025560852487, 314, -2, 0.993670886076, 6.066651834577, 0.002766062854, 6.043154625932, 0.040903013383, 0.88202247191, -2, 307, -9, 0.971518987342, 6.052006120113, -0.01187965161, 6.038778751093, 0.036527138544, 0.887283236994, -9), ('_', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 317, 1, 1.003164556962, 6.060793864566, -0.003091907158, 6.022054208042, 0.019802595493, 0.890449438202, 1, 313, -3, 0.990506329114, 6.044649361406, -0.019236410317, 6.003732449211, 0.001480836662, 0.88418079096, -3), ('append', 16, 0.044943820225, 4.475733430966, 0.139431101511, 0.033172880603, 315, -1, 0.996835443038, 6.0682354239, 0.004349652177, 6.03048856955, 0.028236957001, 0.884831460674, -1, 308, -8, 0.974683544304, 6.072279857636, 0.008394085913, 6.073087308759, 0.07083569621, 0.903225806452, -8), ('args', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 315, -1, 0.996835443038, 6.062174780046, -0.001710991677, 6.04231783291, 0.040066220361, 0.884831460674, -1, 313, -3, 0.990506329114, 6.042903872357, -0.020981899366, 5.950369292334, -0.051882320214, 0.886685552408, -3), ('artifacts', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 313, -3, 0.990506329114, 6.062174780046, -0.001710991677, 5.995631220047, -0.006620392501, 0.879213483146, -3, 310, -6, 0.981012658228, 6.042903872357, -0.020981899366, 6.008280919194, 0.006029306645, 0.878186968839, -6), ('base', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 315, -1, 0.996835443038, 6.063201619417, -0.000684152306, 6.018755782272, 0.016504169723, 0.884831460674, -1, 312, -4, 0.987341772152, 6.042198655586, -0.021687116137, 6.008736850378, 0.006485237829, 0.886363636364, -4), ('bool', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 315, -1, 0.996835443038, 6.060793864566, -0.003091907158, 6.023126539974, 0.020874927425, 0.884831460674, -1, 312, -4, 0.987341772152, 6.044649361406, -0.019236410317, 5.997655549972, -0.004596062577, 0.881355932203, -4), ('check', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 314, -2, 0.993670886076, 6.063201619417, -0.000684152306, 6.011255157909, 0.00900354536, 0.88202247191, -2, 311, -5, 0.98417721519, 6.042198655586, -0.021687116137, 6.059681128759, 0.05742951621, 0.883522727273, -5), ('documented', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 314, -2, 0.993670886076, 6.060793864566, -0.003091907158, 6.000040852198, -0.002210760351, 0.88202247191, -2, 311, -5, 0.98417721519, 6.044649361406, -0.019236410317, 6.00496649485, 0.002714882301, 0.878531073446, -5), ('dst', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 315, -1, 0.996835443038, 6.060793864566, -0.003091907158, 6.015620410197, 0.013368797648, 0.884831460674, -1, 313, -3, 0.990506329114, 6.044649361406, -0.019236410317, 6.030905417458, 0.02865380491, 0.88418079096, -3), ('errors', 23, 0.064606741573, 3.952171474909, 0.176986066975, 0.04210780525, 315, -1, 0.996835443038, 6.069750320557, 0.005864548834, 6.03342305818, 0.031171445631, 0.884831460674, -1, 297, -19, 0.939873417722, 6.113384848449, 0.049499076726, 6.096088177591, 0.093836565043, 0.889221556886, -19), ('failures', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 315, -1, 0.996835443038, 6.063201619417, -0.000684152306, 6.020972901831, 0.018721289282, 0.884831460674, -1, 314, -2, 0.993670886076, 6.042198655586, -0.021687116137, 6.01551213785, 0.013260525301, 0.892045454545, -2), ('findall', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 317, 1, 1.003164556962, 6.060793864566, -0.003091907158, 6.044449778494, 0.042198165946, 0.890449438202, 1, 315, -1, 0.996835443038, 6.044649361406, -0.019236410317, 6.00702187184, 0.004770259291, 0.889830508475, -1), ('list', 7, 0.019662921348, 5.668378508909, 0.077256022676, 0.018380438714, 317, 1, 1.003164556962, 6.064700405264, 0.000814633541, 6.014408411529, 0.01215679898, 0.890449438202, 1, 313, -3, 0.990506329114, 6.043168377395, -0.020717394328, 5.985116796724, -0.017134815825, 0.894285714286, -3), ('main', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 315, -1, 0.996835443038, 6.063201619417, -0.000684152306, 6.004681240237, 0.002429627688, 0.884831460674, -1, 312, -4, 0.987341772152, 6.042198655586, -0.021687116137, 5.975719316081, -0.026532296468, 0.886363636364, -4), ('missing', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 318, 2, 1.006329113924, 6.062174780046, -0.001710991677, 6.018514277638, 0.016262665089, 0.893258426966, 2, 314, -2, 0.993670886076, 6.042903872357, -0.020981899366, 6.02111613152, 0.018864518971, 0.889518413598, -2), ('name', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 315, -1, 0.996835443038, 6.062174780046, -0.001710991677, 6.002035260591, -0.000216351958, 0.884831460674, -1, 312, -4, 0.987341772152, 6.042903872357, -0.020981899366, 5.995442029727, -0.006809582822, 0.883852691218, -4), ('needle', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 315, -1, 0.996835443038, 6.060793864566, -0.003091907158, 6.000754769524, -0.001496843025, 0.884831460674, -1, 313, -3, 0.990506329114, 6.044649361406, -0.019236410317, 5.942019703953, -0.060231908596, 0.88418079096, -3), ('ok', 9, 0.025280898876, 5.305808429524, 0.092975717364, 0.022120404542, 315, -1, 0.996835443038, 6.065792280089, 0.001906508366, 6.023426227133, 0.021174614584, 0.884831460674, -1, 311, -5, 0.98417721519, 6.046606141692, -0.017279630031, 6.04441081571, 0.042159203161, 0.89367816092, -5), ('parser', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 315, -1, 0.996835443038, 6.062174780046, -0.001710991677, 6.002108025517, -0.000143587031, 0.884831460674, -1, 312, -4, 0.987341772152, 6.042903872357, -0.020981899366, 6.023976872757, 0.021725260208, 0.883852691218, -4), ('path', 8, 0.022471910112, 5.475733430966, 0.085291891892, 0.020292300035, 316, 0, 1.0, 6.065282957646, 0.001397185922, 5.98770437779, -0.014547234759, 0.887640449438, 0, 311, -5, 0.98417721519, 6.044616580071, -0.019269191652, 6.003005484353, 0.000753871804, 0.89111747851, -5), ('print', 7, 0.019662921348, 5.668378508909, 0.077256022676, 0.018380438714, 316, 0, 1.0, 6.064700405264, 0.000814633541, 6.02360059739, 0.021348984842, 0.887640449438, 0, 309, -7, 0.977848101266, 6.043168377395, -0.020717394328, 6.039019508142, 0.036767895593, 0.882857142857, -7), ('published', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 314, -2, 0.993670886076, 6.060793864566, -0.003091907158, 5.995987406224, -0.006264206325, 0.88202247191, -2, 313, -3, 0.990506329114, 6.044649361406, -0.019236410317, 5.973912666805, -0.028338945744, 0.88418079096, -3), ('rcl_hits', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 315, -1, 0.996835443038, 6.062174780046, -0.001710991677, 5.996747804412, -0.005503808137, 0.884831460674, -1, 312, -4, 0.987341772152, 6.042903872357, -0.020981899366, 5.98713781991, -0.015113792639, 0.883852691218, -4), ('re', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 316, 0, 1.0, 6.063201619417, -0.000684152306, 6.032247101906, 0.029995489357, 0.887640449438, 0, 312, -4, 0.987341772152, 6.042198655586, -0.021687116137, 6.034920107487, 0.032668494939, 0.886363636364, -4), ('read', 6, 0.016853932584, 5.890770930245, 0.068817493173, 0.016372778094, 315, -1, 0.996835443038, 6.064019912531, 0.000134140808, 6.003598171481, 0.001346558932, 0.884831460674, -1, 314, -2, 0.993670886076, 6.042331135586, -0.021554636137, 6.026563730381, 0.024312117832, 0.894586894587, -2), ('read_text', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 313, -3, 0.990506329114, 6.060793864566, -0.003091907158, 5.995749090414, -0.006502522135, 0.879213483146, -3, 311, -5, 0.98417721519, 6.044649361406, -0.019236410317, 5.967480116012, -0.034771496537, 0.878531073446, -5), ('rel', 16, 0.044943820225, 4.475733430966, 0.139431101511, 0.033172880603, 315, -1, 0.996835443038, 6.0682354239, 0.004349652177, 6.030830557074, 0.028578944525, 0.884831460674, -1, 302, -14, 0.955696202532, 6.072279857636, 0.008394085913, 5.992857583061, -0.009394029488, 0.885630498534, -14), ('replace', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 315, -1, 0.996835443038, 6.060793864566, -0.003091907158, 5.982228045364, -0.020023567185, 0.884831460674, -1, 313, -3, 0.990506329114, 6.044649361406, -0.019236410317, 6.016988721767, 0.014737109218, 0.88418079096, -3), ('root', 15, 0.042134831461, 4.568842835358, 0.133435977377, 0.031746545051, 316, 0, 1.0, 6.067964294208, 0.004078522485, 6.025347324512, 0.023095711963, 0.887640449438, 0, 307, -9, 0.971518987342, 6.067544621821, 0.003658850097, 6.062192189472, 0.059940576923, 0.897660818713, -9), ('s', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 315, -1, 0.996835443038, 6.063201619417, -0.000684152306, 6.003842106697, 0.001590494148, 0.884831460674, -1, 311, -5, 0.98417721519, 6.042198655586, -0.021687116137, 5.984378244254, -0.017873368294, 0.883522727273, -5), ('sdf', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 315, -1, 0.996835443038, 6.062174780046, -0.001710991677, 6.002690577899, 0.00043896535, 0.884831460674, -1, 313, -3, 0.990506329114, 6.042903872357, -0.020981899366, 6.017781164781, 0.015529552232, 0.886685552408, -3), ('self_test', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 315, -1, 0.996835443038, 6.060793864566, -0.003091907158, 6.016011862274, 0.013760249725, 0.884831460674, -1, 313, -3, 0.990506329114, 6.044649361406, -0.019236410317, 5.997307763671, -0.004943848878, 0.88418079096, -3), ('set', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 317, 1, 1.003164556962, 6.060793864566, -0.003091907158, 6.047187344442, 0.044935731894, 0.890449438202, 1, 316, 0, 1.0, 6.044649361406, -0.019236410317, 6.032642187247, 0.030390574698, 0.892655367232, 0), ('shutil', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 315, -1, 0.996835443038, 6.060793864566, -0.003091907158, 6.018348406238, 0.016096793689, 0.884831460674, -1, 314, -2, 0.993670886076, 6.044649361406, -0.019236410317, 5.990487673995, -0.011763938554, 0.887005649718, -2), ('sorted', 9, 0.025280898876, 5.305808429524, 0.092975717364, 0.022120404542, 315, -1, 0.996835443038, 6.065792280089, 0.001906508366, 6.012850849763, 0.010599237214, 0.884831460674, -1, 305, -11, 0.965189873418, 6.046606141692, -0.017279630031, 5.930791721833, -0.071459890716, 0.876436781609, -11), ('str', 13, 0.036516853933, 4.775293712825, 0.120870106332, 0.028756924118, 315, -1, 0.996835443038, 6.067360847171, 0.003475075448, 6.008254599481, 0.006002986932, 0.884831460674, -1, 307, -9, 0.971518987342, 6.05905587301, -0.004829898713, 6.013233943161, 0.010982330612, 0.892441860465, -9), ('subscribed', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 315, -1, 0.996835443038, 6.060793864566, -0.003091907158, 6.012250386418, 0.009998773869, 0.884831460674, -1, 313, -3, 0.990506329114, 6.044649361406, -0.019236410317, 5.95094682934, -0.051304783209, 0.88418079096, -3), ('target', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 315, -1, 0.996835443038, 6.060793864566, -0.003091907158, 6.030513245346, 0.028261632797, 0.884831460674, -1, 313, -3, 0.990506329114, 6.044649361406, -0.019236410317, 6.007567400699, 0.00531578815, 0.88418079096, -3), ('tmp', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 315, -1, 0.996835443038, 6.062174780046, -0.001710991677, 6.018565146979, 0.01631353443, 0.884831460674, -1, 316, 0, 1.0, 6.042903872357, -0.020981899366, 6.051616651601, 0.049365039052, 0.895184135977, 0), ('warnings', 13, 0.036516853933, 4.775293712825, 0.120870106332, 0.028756924118, 314, -2, 0.993670886076, 6.067360847171, 0.003475075448, 5.977623976309, -0.02462763624, 0.88202247191, -2, 303, -13, 0.958860759494, 6.05905587301, -0.004829898713, 6.011521104027, 0.009269491479, 0.880813953488, -13), ('work', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 315, -1, 0.996835443038, 6.062174780046, -0.001710991677, 6.02395501458, 0.021703402031, 0.884831460674, -1, 311, -5, 0.98417721519, 6.042903872357, -0.020981899366, 5.95582400474, -0.046427607809, 0.881019830028, -5)], (45, (305.108859498562, 305.997748387451, 290.997748387451, 309.997748387451), (309.153303943007, 308.997748387451, 306.997748387451, 311.997748387451)), ((0, 0, 0, 0, 0, 45), ([], [], [], [], [], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work']), [('errors', 23, 290.997748387451, 308.997748387451), ('append', 16, 301.997748387451, 308.997748387451), ('rel', 16, 295.997748387451, 308.997748387451), ('root', 15, 300.997748387451, 309.997748387451), ('str', 13, 300.997748387451, 308.997748387451), ('warnings', 13, 296.997748387451, 307.997748387451), ('REQUIRED', 11, 300.997748387451, 307.997748387451), ('ok', 9, 304.997748387451, 308.997748387451), ('sorted', 9, 298.997748387451, 308.997748387451), ('Path', 8, 304.997748387451, 309.997748387451)], [('_', 3, 306.997748387451, 310.997748387451), ('bool', 3, 305.997748387451, 308.997748387451), ('documented', 3, 304.997748387451, 307.997748387451), ('dst', 3, 306.997748387451, 308.997748387451), ('findall', 3, 308.997748387451, 310.997748387451), ('needle', 3, 306.997748387451, 308.997748387451), ('published', 3, 306.997748387451, 307.997748387451), ('read_text', 3, 304.997748387451, 306.997748387451), ('replace', 3, 306.997748387451, 308.997748387451), ('self_test', 3, 306.997748387451, 308.997748387451)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-burrows-wheeler inventory")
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
