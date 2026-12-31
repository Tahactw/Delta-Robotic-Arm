import ast,collections,math,os,unittest
# Distinct case-sensitively; Burrows-Wheeler transform/MTF/run-length profile.
# MTF run-length convention: zero-run length r charged ceil(log2(r+1))+1 bits,
# nonzero index j charged ceil(log2(j+1))+2 bits.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 472, 178, 0.377118644068, 392, 0.830508474576, 1.204081632653, 1.0, 0.561688120185, 1, 4, 80, 0.169851380042, 446, 25, 0.053191489362, -54, 0.878923766816, 1, 127.648305084746, 109.5, 1, 419, 0, 0.0, 52.485169491525, 37.0, 49.809592878961, 0, 147, 80, 0.169491525424, 0.209745762712, 0.254237288136, 0.302966101695, 42.993630573248, 14.0, 50.333136082312, 0, 146, 25, 0.053078556263, 0.138004246285, 0.244161358811, 0.397027600849, 6.688257907587, 3156.857732380867, 6.702458030533, 0.021918914504, 1.003281009829, 6.260875078408, 2955.133037008698, 6.274167806813, -0.406371309217, 0.939170880949, 3161, 6.711252653928, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202), [(-812.866962991302, 0.784270975852, 812.866962991302), (-812.866962991302, 0.784270975852, 812.866962991302), (-200.866962991302, 0.936353940751, 200.866962991302), (-191.400886641, 0.939170880949, 191.400886641), (-193.400886641, 0.938574304317, 193.400886641), (-1293.866962991302, 0.695489064959, 1293.866962991302)], [(1, 335), (2, 41), (3, 9), (4, 7)], (7, [('Q_START', 4), ('axes', 4), ('axes', 4), ('float', 4), ('os', 4), ('r', 4), ('x', 4)], ['main', 'ap', 'KI_PID', 'tau', 'T_END', 'qd', 'k', 'ff', 'qdd', 'T_END'], ['x', 'sel', 'x', 'float', 'stats', 'float', 'float', 'float', 'float', 'r']), ([('main', 1), ('ap', 1), ('KI_PID', 1), ('tau', 1), ('T_END', 1), ('qd', 1), ('k', 1), ('ff', 1), ('qdd', 1), ('T_END', 1)], [('stats', 2), ('float', 2), ('i', 1), ('x', 4), ('sel', 1), ('x', 1), ('float', 1), ('stats', 1), ('float', 4), ('r', 1)], [82, 24, 11, 135, 17, 107, 73, 53, 108, 4], [0, 49, 1, 3, 4, 1, 0, 0, 0, 15], [18, 18, 18, 15, 12, 9, 9, 9, 9, 8, 8, 8, 8, 7, 7, 7, 6, 6, 6, 6, 6, 6, 6, 6, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], [(0, 80), (1, 19), (2, 11), (3, 10), (4, 10), (5, 4), (6, 7), (7, 2), (8, 3), (9, 3), (10, 3), (11, 4), (12, 2), (13, 3), (15, 5), (16, 3), (17, 8), (18, 5), (19, 3), (20, 1), (22, 4), (23, 4), (24, 4), (25, 6), (26, 1), (27, 3), (28, 5), (29, 4), (30, 1), (31, 3), (32, 2), (33, 3), (34, 2), (35, 4), (36, 2), (37, 3), (39, 2), (40, 2), (41, 2), (42, 3), (43, 1), (44, 4), (45, 1), (46, 3), (47, 5), (49, 1), (51, 3), (52, 3), (53, 5), (54, 3), (55, 2), (56, 1), (57, 1), (58, 1), (59, 2), (60, 1), (61, 1), (62, 2), (63, 2), (64, 5), (65, 2), (66, 1), (67, 2), (68, 1), (69, 1), (70, 2), (72, 2), (73, 6), (74, 1), (75, 1), (76, 3), (78, 4), (79, 3), (80, 2), (81, 3), (82, 4), (83, 1), (85, 1), (86, 3), (87, 2), (88, 2), (90, 1), (91, 4), (92, 3), (93, 3), (94, 3), (95, 2), (96, 3), (97, 2), (98, 1), (100, 4), (101, 1), (102, 1), (103, 2), (104, 3), (105, 2), (106, 1), (107, 2), (108, 1), (109, 3), (110, 2), (111, 4), (112, 2), (113, 1), (114, 2), (115, 3), (116, 1), (117, 1), (118, 2), (119, 1), (120, 1), (122, 2), (123, 3), (124, 1), (125, 2), (126, 1), (127, 1), (128, 1), (129, 3), (130, 1), (131, 1), (132, 2), (133, 4), (134, 3), (135, 3), (136, 7), (137, 1), (138, 1), (139, 3), (140, 5), (141, 2), (142, 3), (143, 2), (144, 3), (145, 5), (146, 7), (147, 3)], [(0, 25), (1, 40), (2, 20), (3, 30), (4, 25), (5, 18), (6, 18), (7, 11), (8, 10), (9, 7), (10, 17), (11, 3), (12, 4), (13, 5), (14, 5), (15, 6), (16, 4), (17, 5), (18, 1), (19, 7), (20, 2), (21, 6), (22, 2), (23, 3), (24, 1), (25, 3), (26, 3), (27, 1), (30, 2), (31, 2), (33, 2), (34, 1), (35, 1), (36, 2), (37, 2), (38, 2), (39, 1), (40, 1), (41, 3), (42, 1), (43, 1), (44, 2), (46, 7), (47, 1), (48, 1), (49, 1), (51, 2), (52, 1), (53, 5), (54, 1), (56, 2), (58, 2), (59, 1), (61, 1), (62, 1), (64, 1), (65, 1), (67, 1), (68, 3), (71, 2), (72, 1), (73, 2), (74, 1), (76, 2), (77, 1), (79, 1), (81, 1), (84, 3), (85, 2), (87, 1), (88, 1), (89, 3), (90, 3), (91, 4), (92, 2), (94, 2), (95, 1), (96, 2), (97, 1), (100, 1), (101, 2), (102, 2), (103, 1), (105, 1), (106, 1), (107, 1), (108, 2), (109, 1), (110, 1), (111, 1), (112, 2), (113, 1), (114, 1), (116, 1), (118, 4), (119, 3), (121, 2), (122, 2), (123, 1), (124, 2), (125, 3), (126, 2), (127, 2), (128, 2), (129, 2), (130, 2), (131, 3), (132, 3), (133, 2), (134, 5), (135, 2), (136, 3), (137, 1), (138, 3), (139, 3), (140, 4), (141, 4), (142, 3), (143, 1), (144, 5), (145, 2), (146, 8)]), [62, 96, 131, 41, 2, 92, 21, 15, 14, 15], [46, 46, 144, 146, 146, 53, 53, 53, 146, 79], [(1, 2, 1.0, 0.0, -0.0, 0, 0.0), (2, 3, 1.0, 0.0, 1.377443751082, 1, 1.5), (4, 5, 1.0, 0.0, 2.402410118609, 2, 1.666666666667), (8, 9, 1.0, 0.0, 2.721804688852, 4, 1.8), (16, 17, 1.0, 0.0, 3.545748799943, 8, 1.888888888889), (32, 32, 0.969696969697, 0.030303030303, 4.021580263375, 15, 1.882352941176), (64, 56, 0.861538461538, 0.138461538462, 4.697811255115, 24, 1.75), (128, 118, 0.914728682171, 0.085271317829, 5.45131473987, 62, 2.107142857143), (256, 230, 0.894941634241, 0.105058365759, 5.861170497429, 112, 1.949152542373), (471, 392, 0.830508474576, 0.169491525424, 6.274167806813, 162, 1.704347826087)], [(382, 0.809322033898, 0.190677966102, 6.214035665511, -10, 0.974489795918, -0.060132141302, 0.990415917592, 227), (391, 0.828389830508, 0.171610169492, 6.230937901918, -1, 0.997448979592, -0.043229904895, 0.993109858355, 336), (391, 0.828389830508, 0.171610169492, 6.174760475001, -1, 0.997448979592, -0.099407331811, 0.984156092908, 71), (382, 0.809322033898, 0.190677966102, 5.578669425333, -10, 0.974489795918, -0.69549838148, 0.889148903425, 48), (331, 0.788095238095, 0.211904761905, 5.670460848782, -61, 0.844387755102, -0.60370695803, 0.90377895896, 256), (354, 0.75, 0.25, 4.841893037088, -38, 0.90306122449, -1.432274769725, 0.771718765926, 98), (344, 0.728813559322, 0.271186440678, 5.23295741847, -48, 0.877551020408, -1.041210388342, 0.834048049016, 331), (387, 0.819915254237, 0.180084745763, 6.151059975837, -5, 0.987244897959, -0.123107830975, 0.98037861996, 251), (404, 0.85593220339, 0.14406779661, 6.347094368362, 12, 1.030612244898, 0.072926561549, 1.011623304284, 204), (392, 0.830508474576, 0.169491525424, 6.282147477895, 0, 1.0, 0.007979671082, 1.001271829401, 177), (391, 0.830148619958, 0.169851380042, 6.249092443438, -1, 0.997448979592, -0.025075363374, 0.996003396124, 177), (392, 0.830508474576, 0.169491525424, 6.255757967188, 0, 1.0, -0.018409839624, 0.997065771877, 178), (392, 0.830508474576, 0.169491525424, 6.231842820754, 0, 1.0, -0.042324986059, 0.993254087656, 178)], 0.589523980963135, [], [(6.709745762712, 0.435577955899, 1.069424020733, 6.688257907587, 0.007718791557, 0.427859164342, 9), (6.693617021277, 0.419449214464, 1.06685336245, 6.672793995676, -0.007745120353, 0.427194334817, 9)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 6.253041125688, 3.65893899432, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.020097826646, 1.003008413887, 0.426469135863, 1.067972223408, 0.321008124136), (-6.660441289383, 0.003008413887, -6.254069980166, 0.003203265718, -106.382436363733), (0.359800586731, 1.053858016618, 0.766171895948, 1.122115301908, 5.746835886469), (1.319460883971, 1.197508144336, 1.725832193187, 1.275069498669, 21.074799315058), (0.0, 1.0, 0.406371309217, 1.06476895769, 0.0), (0.004246284501, 1.000635620034, 0.410617593718, 1.065445746171, 0.067822847029), (0.511115333778, 1.076508096862, 0.917486642995, 1.14623240424, 8.163677466366), (2.340692306476, 1.350374762549, 2.747063615693, 1.437837128409, 37.386194025569), (-1.401805974009, 0.790165741168, -0.995434664792, 0.841343952626, -22.390038188911), (-0.68696923549, 0.897168593199, -0.280597926274, 0.955277267852, -10.972465307198), (0.293366919456, 1.043913659416, 0.699738228673, 1.111526859054, 4.685738719751), (-0.194147930854, 0.97093828395, 0.212223378363, 1.033824944582, -3.100985205304), (0.184701840492, 1.027647744783, 0.591073149708, 1.094207418084, 2.950109600651), (0.094970887194, 1.014216051361, 0.501342196411, 1.07990576788, 1.516901647258), (0.0, 1.0, 0.406371309217, 1.06476895769, 0.0), (0.167156380737, 1.025021390914, 0.573527689954, 1.091410958013, 2.669868596382), (-0.528159700629, 0.920940557123, -0.121788391412, 0.980588917102, -8.435914874227), (0.369726898004, 1.055343871442, 0.77609820722, 1.123697394, 5.905381714205), (-0.201175666464, 0.969886312621, 0.205195642753, 1.032704838167, -3.213234169575), (0.047923549253, 1.007173605067, 0.45429485847, 1.07240718968, 0.765448370049), (-0.054750609422, 0.991804462414, 0.351620699794, 1.056042603676, -0.874492089886), (-0.187221477956, 0.971975094419, 0.21914983126, 1.034928908185, -2.990353956927), (0.234595678216, 1.035116279411, 0.640966987432, 1.102159681916, 3.747027970772), (0.223602416104, 1.033470714297, 0.62997372532, 1.100407535265, 3.57144050498), (0.202547144894, 1.030318981953, 0.608918454111, 1.097051668502, 3.235139807732), (0.309166334236, 1.0462786504, 0.715537643453, 1.11404502804, 4.938091403963), (0.258236513792, 1.038655041054, 0.664607823009, 1.105927645462, 4.124626027272), (0.325021341142, 1.048651962888, 0.731392650358, 1.116572057503, 5.191332021197), (-6.61793064872, 0.009371768688, -6.211559339503, 0.009978768378, -105.703444487869), (0.32299278514, 1.048348311346, 0.729364094357, 1.116248738767, 5.158931355778), (-6.660801648883, 0.002954472207, -6.254430339667, 0.003145830292, -106.388192126743), (-5.257581542286, 0.21300041045, -4.851210233069, 0.226796225023, -83.975567015498), (-0.488853417947, 0.926824256328, -0.08248210873, 0.986853697372, -7.808103902784), (-6.625404273702, 0.00825305284, -6.219032964486, 0.008787594471, -105.822815322258)], [(86.674731810364, 1.844986645807, 111.855035088855, 2.445249509671), (84.606549992182, 1.824824068076, 109.786853270673, 2.418527075976), (105.071742243639, 2.024337972477, 130.25204552213, 2.682952446217), (161.065836104842, 2.570220960155, 186.246139383333, 3.406437416144), (116.089876458517, 2.131753087342, 141.270179737008, 2.825314862526), (74.424731810364, 1.725562146938, 99.605035088855, 2.286970479323), (74.424731810364, 1.725562146938, 99.605035088855, 2.286970479323), (96.314328413336, 1.938962482021, 121.494631691827, 2.569800203816), (116.297198720966, 2.133774259366, 141.477501999457, 2.827993618989), (69.24632439307, 1.675078170549, 94.426627671561, 2.220061638118), (62.66816856454, 1.610948132728, 87.848471843031, 2.135067015585), (-78.854168893791, 0.231255542535, -53.6738656153, 0.306494089416), (-95.80186572915, 0.066033485264, -70.621562450659, 0.087517352947), (-102.263166278808, 0.003042662392, -77.082863000317, 0.00403258676)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.132653061224, 8.879583249613), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.142857142857, 7.879583249613), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.145408163265, 7.294620748892), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.102040816327, 6.879583249613), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.040816326531, 6.557655154725), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.117346938776, 6.294620748892), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.040816326531, 6.072228327555), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.071428571429, 5.879583249613), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.058673469388, 5.70965824817), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.145408163265, 4.879257629481)], [('DT', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 391, -1, 0.997448979592, 6.68109215425, 0.000553038221, 6.271062380305, -0.003105426508, 0.830148619958, -1, 386, -6, 0.984693877551, 6.667022364246, -0.013516751783, 6.209327938134, -0.064839868679, 0.828326180258, -6), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.272032123639, -0.002135683174, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.187556969111, -0.086610837701, 0.829424307036, -3), ('KD', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 392, 0, 1.0, 6.678655458446, -0.001883657583, 6.286520557942, 0.012352751129, 0.832271762208, 0, 391, -1, 0.997448979592, 6.667384165276, -0.013154950753, 6.250812525853, -0.02335528096, 0.83368869936, -1), ('KI_PID', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 392, 0, 1.0, 6.678655458446, -0.001883657583, 6.285320007055, 0.011152200242, 0.832271762208, 0, 391, -1, 0.997448979592, 6.667384165276, -0.013154950753, 6.287563205401, 0.013395398589, 0.83368869936, -1), ('KP', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 392, 0, 1.0, 6.678655458446, -0.001883657583, 6.290212765375, 0.016044958562, 0.832271762208, 0, 391, -1, 0.997448979592, 6.667384165276, -0.013154950753, 6.260069658407, -0.014098148405, 0.83368869936, -1), ('Q_START', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 393, 1, 1.002551020408, 6.679698490352, -0.000840625677, 6.287721671674, 0.013553864862, 0.834394904459, 1, 391, -1, 0.997448979592, 6.66652973132, -0.014009384709, 6.255158761933, -0.01900904488, 0.83547008547, -1), ('Q_STEP', 5, 0.010615711253, 6.557655154725, 0.04825286817, 0.010420442483, 393, 1, 1.002551020408, 6.680474081792, -6.5034237e-05, 6.284127586933, 0.009959780121, 0.834394904459, 1, 391, -1, 0.997448979592, 6.666460508509, -0.01407860752, 6.281759688701, 0.007591881888, 0.837259100642, -1), ('T_END', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.290307872981, 0.016140066168, 0.830148619958, -1, 388, -4, 0.989795918367, 6.667384165276, -0.013154950753, 6.211036247973, -0.06313155884, 0.827292110874, -4), ('_', 15, 0.031847133758, 4.972692654004, 0.109770952004, 0.023705573059, 391, -1, 0.997448979592, 6.684071421262, 0.003532305233, 6.229854891429, -0.044312915384, 0.830148619958, -1, 382, -10, 0.974489795918, 6.690025040516, 0.009485924487, 6.300358639476, 0.026190832663, 0.835886214442, -10), ('abs', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.229951975238, -0.044215831575, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.229059851554, -0.045107955259, 0.829424307036, -3), ('ap', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 390, -2, 0.994897959184, 6.679698490352, -0.000840625677, 6.279623917442, 0.00545611063, 0.828025477707, -2, 388, -4, 0.989795918367, 6.66652973132, -0.014009384709, 6.26025670422, -0.013911102593, 0.82905982906, -4), ('args', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 391, -1, 0.997448979592, 6.68109215425, 0.000553038221, 6.294185830179, 0.020018023366, 0.830148619958, -1, 388, -4, 0.989795918367, 6.667022364246, -0.013516751783, 6.264482725381, -0.009685081432, 0.832618025751, -4), ('ax', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 390, -2, 0.994897959184, 6.678655458446, -0.001883657583, 6.264021509675, -0.010146297137, 0.828025477707, -2, 388, -4, 0.989795918367, 6.667384165276, -0.013154950753, 6.255025261281, -0.019142545532, 0.827292110874, -4), ('axes', 9, 0.019108280255, 5.70965824817, 0.075623570382, 0.016331279268, 391, -1, 0.997448979592, 6.682430857406, 0.001891741376, 6.249360825113, -0.0248069817, 0.830148619958, -1, 389, -3, 0.992346938776, 6.671618171492, -0.008920944537, 6.310621633052, 0.03645382624, 0.840172786177, -3), ('bench', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 391, -1, 0.997448979592, 6.679698490352, -0.000840625677, 6.252662142101, -0.021505664712, 0.830148619958, -1, 387, -5, 0.987244897959, 6.66652973132, -0.014009384709, 6.19995665981, -0.074211147002, 0.826923076923, -5), ('c', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.267212653891, -0.006955152922, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.218990411939, -0.055177394874, 0.829424307036, -3), ('col', 9, 0.019108280255, 5.70965824817, 0.075623570382, 0.016331279268, 390, -2, 0.994897959184, 6.682430857406, 0.001891741376, 6.246705371837, -0.027462434976, 0.828025477707, -2, 389, -3, 0.992346938776, 6.671618171492, -0.008920944537, 6.254902249629, -0.019265557183, 0.840172786177, -3), ('ctl', 5, 0.010615711253, 6.557655154725, 0.04825286817, 0.010420442483, 391, -1, 0.997448979592, 6.680474081792, -6.5034237e-05, 6.251338492467, -0.022829314345, 0.830148619958, -1, 387, -5, 0.987244897959, 6.666460508509, -0.01407860752, 6.220753720868, -0.053414085945, 0.82869379015, -5), ('default', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.259086716587, -0.015081090225, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.24396947982, -0.030198326993, 0.829424307036, -3), ('e', 7, 0.014861995754, 6.072228327555, 0.062553366486, 0.013508704919, 391, -1, 0.997448979592, 6.681606143442, 0.001067027413, 6.278352614859, 0.004184808046, 0.830148619958, -1, 385, -7, 0.982142857143, 6.668113963956, -0.012425152073, 6.221809795768, -0.052358011044, 0.827956989247, -7), ('err', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.267514163359, -0.006653643454, 0.830148619958, -1, 388, -4, 0.989795918367, 6.667384165276, -0.013154950753, 6.230853816104, -0.043313990709, 0.827292110874, -4), ('f', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 391, -1, 0.997448979592, 6.68109215425, 0.000553038221, 6.243910793296, -0.030257013517, 0.830148619958, -1, 385, -7, 0.982142857143, 6.667022364246, -0.013516751783, 6.262943689267, -0.011224117546, 0.826180257511, -7), ('fig', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 391, -1, 0.997448979592, 6.679698490352, -0.000840625677, 6.233219223223, -0.040948583589, 0.830148619958, -1, 388, -4, 0.989795918367, 6.66652973132, -0.014009384709, 6.229816140255, -0.044351666557, 0.82905982906, -4), ('float', 7, 0.014861995754, 6.072228327555, 0.062553366486, 0.013508704919, 392, 0, 1.0, 6.681606143442, 0.001067027413, 6.27416019323, -7.613583e-06, 0.832271762208, 0, 389, -3, 0.992346938776, 6.668113963956, -0.012425152073, 6.273492013245, -0.000675793568, 0.836559139785, -3), ('gazebo', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.279963909048, 0.005796102235, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.25393555757, -0.020232249243, 0.829424307036, -3), ('inertia', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 389, -3, 0.992346938776, 6.679698490352, -0.000840625677, 6.269681278902, -0.00448652791, 0.825902335456, -3, 384, -8, 0.979591836735, 6.66652973132, -0.014009384709, 6.199566274428, -0.074601532384, 0.820512820513, -8), ('join', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 395, 3, 1.007653061224, 6.678655458446, -0.001883657583, 6.299652723393, 0.02548491658, 0.83864118896, 3, 392, 0, 1.0, 6.667384165276, -0.013154950753, 6.27432911969, 0.000161312877, 0.835820895522, 0), ('k', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 391, -1, 0.997448979592, 6.679698490352, -0.000840625677, 6.259897415912, -0.0142703909, 0.830148619958, -1, 388, -4, 0.989795918367, 6.66652973132, -0.014009384709, 6.221554276123, -0.05261353069, 0.82905982906, -4), ('key', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.236376549724, -0.037791257088, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.218644497421, -0.055523309392, 0.829424307036, -3), ('ki', 8, 0.016985138004, 5.879583249613, 0.069221512566, 0.014948723624, 393, 1, 1.002551020408, 6.682046156411, 0.001507040382, 6.280719749292, 0.00655194248, 0.834394904459, 1, 388, -4, 0.989795918367, 6.669663659895, -0.010875456134, 6.275666212101, 0.001498405288, 0.836206896552, -4), ('label', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 390, -2, 0.994897959184, 6.679698490352, -0.000840625677, 6.265381792222, -0.008786014591, 0.828025477707, -2, 388, -4, 0.989795918367, 6.66652973132, -0.014009384709, 6.261609882904, -0.012557923908, 0.82905982906, -4), ('len', 8, 0.016985138004, 5.879583249613, 0.069221512566, 0.014948723624, 391, -1, 0.997448979592, 6.682046156411, 0.001507040382, 6.245699783186, -0.028468023627, 0.830148619958, -1, 389, -3, 0.992346938776, 6.669663659895, -0.010875456134, 6.22950099484, -0.044666811973, 0.838362068966, -3), ('math', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 392, 0, 1.0, 6.68109215425, 0.000553038221, 6.287148904166, 0.012981097353, 0.832271762208, 0, 389, -3, 0.992346938776, 6.667022364246, -0.013516751783, 6.27457429063, 0.000406483818, 0.834763948498, -3), ('max', 8, 0.016985138004, 5.879583249613, 0.069221512566, 0.014948723624, 391, -1, 0.997448979592, 6.682046156411, 0.001507040382, 6.266348032707, -0.007819774106, 0.830148619958, -1, 386, -6, 0.984693877551, 6.669663659895, -0.010875456134, 6.215862627849, -0.058305178964, 0.831896551724, -6), ('name', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 391, -1, 0.997448979592, 6.68109215425, 0.000553038221, 6.248228763463, -0.02593904335, 0.830148619958, -1, 387, -5, 0.987244897959, 6.667022364246, -0.013516751783, 6.222480600189, -0.051687206624, 0.830472103004, -5), ('open', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.256454004276, -0.017713802536, 0.830148619958, -1, 390, -2, 0.994897959184, 6.667384165276, -0.013154950753, 6.258471894116, -0.015695912697, 0.831556503198, -2), ('os', 5, 0.010615711253, 6.557655154725, 0.04825286817, 0.010420442483, 392, 0, 1.0, 6.680474081792, -6.5034237e-05, 6.26648675534, -0.007681051473, 0.832271762208, 0, 391, -1, 0.997448979592, 6.666460508509, -0.01407860752, 6.279084116809, 0.004916309997, 0.837259100642, -1), ('out', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 392, 0, 1.0, 6.678655458446, -0.001883657583, 6.276025723254, 0.001857916441, 0.832271762208, 0, 391, -1, 0.997448979592, 6.667384165276, -0.013154950753, 6.265416778101, -0.008751028712, 0.83368869936, -1), ('out_dir', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 394, 2, 1.005102040816, 6.679698490352, -0.000840625677, 6.30352659802, 0.029358791207, 0.836518046709, 2, 391, -1, 0.997448979592, 6.66652973132, -0.014009384709, 6.313945608866, 0.039777802054, 0.83547008547, -1), ('p', 12, 0.025477707006, 5.294620748892, 0.093501947624, 0.020192202127, 390, -2, 0.994897959184, 6.683359532279, 0.00282041625, 6.263034477395, -0.011133329417, 0.828025477707, -2, 383, -9, 0.977040816327, 6.679539369755, -0.000999746274, 6.271398827466, -0.002768979347, 0.832608695652, -9), ('path', 9, 0.019108280255, 5.70965824817, 0.075623570382, 0.016331279268, 391, -1, 0.997448979592, 6.682430857406, 0.001891741376, 6.233395757685, -0.040772049128, 0.830148619958, -1, 388, -4, 0.989795918367, 6.671618171492, -0.008920944537, 6.250716289482, -0.023451517331, 0.838012958963, -4), ('payload', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 391, -1, 0.997448979592, 6.68109215425, 0.000553038221, 6.235248461679, -0.038919345134, 0.830148619958, -1, 384, -8, 0.979591836735, 6.667022364246, -0.013516751783, 6.236802233261, -0.037365573551, 0.824034334764, -8), ('payload_kg', 5, 0.010615711253, 6.557655154725, 0.04825286817, 0.010420442483, 391, -1, 0.997448979592, 6.680474081792, -6.5034237e-05, 6.300967913759, 0.026800106946, 0.830148619958, -1, 390, -2, 0.994897959184, 6.666460508509, -0.01407860752, 6.288507127023, 0.01433932021, 0.835117773019, -2), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.275915919055, 0.001748112243, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.25305915294, -0.021108653872, 0.829424307036, -3), ('q', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 391, -1, 0.997448979592, 6.68109215425, 0.000553038221, 6.266937159361, -0.007230647452, 0.830148619958, -1, 386, -6, 0.984693877551, 6.667022364246, -0.013516751783, 6.251308034808, -0.022859772004, 0.828326180258, -6), ('qd', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 391, -1, 0.997448979592, 6.68109215425, 0.000553038221, 6.271398997658, -0.002768809154, 0.830148619958, -1, 385, -7, 0.982142857143, 6.667022364246, -0.013516751783, 6.226867352032, -0.047300454781, 0.826180257511, -7), ('qdes', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.289209880333, 0.01504207352, 0.830148619958, -1, 387, -5, 0.987244897959, 6.667384165276, -0.013154950753, 6.213785302051, -0.060382504762, 0.825159914712, -5), ('qq', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 392, 0, 1.0, 6.679698490352, -0.000840625677, 6.294131406175, 0.019963599362, 0.832271762208, 0, 388, -4, 0.989795918367, 6.66652973132, -0.014009384709, 6.271665535246, -0.002502271566, 0.82905982906, -4), ('r', 18, 0.03821656051, 4.70965824817, 0.124757439597, 0.026941978229, 391, -1, 0.997448979592, 6.684648850409, 0.00410973438, 6.239393508111, -0.034774298702, 0.830148619958, -1, 385, -7, 0.982142857143, 6.70263625353, 0.022097137501, 6.273053200257, -0.001114606556, 0.848017621145, -7), ('rows', 18, 0.03821656051, 4.70965824817, 0.124757439597, 0.026941978229, 392, 0, 1.0, 6.684648850409, 0.00410973438, 6.270035323518, -0.004132483295, 0.832271762208, 0, 382, -10, 0.974489795918, 6.70263625353, 0.022097137501, 6.230766206867, -0.043401599946, 0.84140969163, -10), ('run_step', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 392, 0, 1.0, 6.678655458446, -0.001883657583, 6.281902808007, 0.007735001195, 0.832271762208, 0, 391, -1, 0.997448979592, 6.667384165276, -0.013154950753, 6.268512138888, -0.005655667925, 0.83368869936, -1), ('series', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.262496781265, -0.011671025548, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.269289185511, -0.004878621302, 0.829424307036, -3), ('sqrt', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 392, 0, 1.0, 6.678655458446, -0.001883657583, 6.267290118788, -0.006877688025, 0.832271762208, 0, 391, -1, 0.997448979592, 6.667384165276, -0.013154950753, 6.264060504776, -0.010107302036, 0.83368869936, -1), ('ss', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.252819661082, -0.021348145731, 0.830148619958, -1, 389, -3, 0.992346938776, 6.667384165276, -0.013154950753, 6.245994497697, -0.028173309116, 0.829424307036, -3), ('stats', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 391, -1, 0.997448979592, 6.679698490352, -0.000840625677, 6.236594867666, -0.037572939146, 0.830148619958, -1, 388, -4, 0.989795918367, 6.66652973132, -0.014009384709, 6.210249385662, -0.063918421151, 0.82905982906, -4), ('sum', 7, 0.014861995754, 6.072228327555, 0.062553366486, 0.013508704919, 391, -1, 0.997448979592, 6.681606143442, 0.001067027413, 6.266182500622, -0.007985306191, 0.830148619958, -1, 386, -6, 0.984693877551, 6.668113963956, -0.012425152073, 6.240922023974, -0.033245782838, 0.830107526882, -6), ('t', 9, 0.019108280255, 5.70965824817, 0.075623570382, 0.016331279268, 390, -2, 0.994897959184, 6.682430857406, 0.001891741376, 6.248686171563, -0.025481635249, 0.828025477707, -2, 381, -11, 0.97193877551, 6.671618171492, -0.008920944537, 6.232509036867, -0.041658769946, 0.822894168467, -11), ('tau', 8, 0.016985138004, 5.879583249613, 0.069221512566, 0.014948723624, 391, -1, 0.997448979592, 6.682046156411, 0.001507040382, 6.274680260283, 0.00051245347, 0.830148619958, -1, 383, -9, 0.977040816327, 6.669663659895, -0.010875456134, 6.173463788342, -0.100704018471, 0.825431034483, -9), ('taus', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 392, 0, 1.0, 6.679698490352, -0.000840625677, 6.271348348154, -0.002819458659, 0.832271762208, 0, 391, -1, 0.997448979592, 6.66652973132, -0.014009384709, 6.275290587696, 0.001122780883, 0.83547008547, -1), ('tip', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.262609606246, -0.011558200567, 0.830148619958, -1, 390, -2, 0.994897959184, 6.667384165276, -0.013154950753, 6.2020992654, -0.072068541413, 0.831556503198, -2), ('track', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 390, -2, 0.994897959184, 6.679698490352, -0.000840625677, 6.263689522352, -0.01047828446, 0.828025477707, -2, 388, -4, 0.989795918367, 6.66652973132, -0.014009384709, 6.214792028342, -0.05937577847, 0.82905982906, -4), ('w', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 391, -1, 0.997448979592, 6.678655458446, -0.001883657583, 6.278585757447, 0.004417950634, 0.830148619958, -1, 390, -2, 0.994897959184, 6.667384165276, -0.013154950753, 6.244273203325, -0.029894603487, 0.831556503198, -2), ('x', 18, 0.03821656051, 4.70965824817, 0.124757439597, 0.026941978229, 391, -1, 0.997448979592, 6.684648850409, 0.00410973438, 6.279875566954, 0.005707760142, 0.830148619958, -1, 386, -6, 0.984693877551, 6.70263625353, 0.022097137501, 6.245634386398, -0.028533420414, 0.850220264317, -6)], (63, (381.662340129695, 381.725832193188, 374.725832193188, 385.725832193188), (384.979800447156, 384.725832193188, 382.725832193188, 388.725832193188)), ((0, 0, 0, 0, 0, 63), ([], [], [], [], [], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', '_', 'abs', 'ap', 'args', 'ax', 'axes', 'bench', 'c', 'col', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'ki', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'r', 'rows', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 't', 'tau', 'taus', 'tip', 'track', 'w', 'x']), [('r', 18, 378.725832193188, 384.725832193188), ('rows', 18, 375.725832193188, 385.725832193188), ('x', 18, 379.725832193188, 384.725832193188), ('_', 15, 375.725832193188, 384.725832193188), ('p', 12, 376.725832193188, 383.725832193188), ('axes', 9, 382.725832193188, 384.725832193188), ('col', 9, 382.725832193188, 383.725832193188), ('path', 9, 381.725832193188, 384.725832193188), ('t', 9, 374.725832193188, 383.725832193188), ('ki', 8, 381.725832193188, 386.725832193188)], [('INTEGRAL_CLAMP', 3, 382.725832193188, 384.725832193188), ('KD', 3, 384.725832193188, 385.725832193188), ('KI_PID', 3, 384.725832193188, 385.725832193188), ('KP', 3, 384.725832193188, 385.725832193188), ('T_END', 3, 381.725832193188, 384.725832193188), ('abs', 3, 382.725832193188, 384.725832193188), ('ax', 3, 381.725832193188, 383.725832193188), ('c', 3, 382.725832193188, 384.725832193188), ('default', 3, 382.725832193188, 384.725832193188), ('err', 3, 381.725832193188, 384.725832193188)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-burrows-wheeler inventory")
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
