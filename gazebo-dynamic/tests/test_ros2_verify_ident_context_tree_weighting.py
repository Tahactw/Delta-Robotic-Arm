import ast,collections,math,os,unittest
# Distinct case-sensitively; context-tree-weighting KT-estimator profile.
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
 def ctw(seq,D=2,alpha=0.5,w=0.5,Vkt=None):
  seq=list(seq); n=len(seq)
  if Vkt is None: Vkt=len(set(seq))
  # node: [counts,T,logPe,logPw,sum_child_logPw]
  nodes={():[collections.Counter(),0,0.0,0.0,0.0]}
  bits=[]
  def logaddexp(a,b):
   m=max(a,b); return m+math.log(math.exp(a-m)+math.exp(b-m))
  for t,tok in enumerate(seq):
   path=[()]
   for d in range(1,D+1):
    if t>=d: path.append(tuple(seq[t-d:t]))
   for ctx in path:
    if ctx not in nodes: nodes[ctx]=[collections.Counter(),0,0.0,0.0,0.0]
   before=nodes[()][3]
   newPe={}; newPw={}
   for ctx in path:
    nd=nodes[ctx]
    newPe[ctx]=nd[2]+(math.log((nd[0].get(tok,0)+alpha)/(nd[1]+alpha*Vkt)) if Vkt else 0.0)
   for ctx in reversed(path):
    if len(ctx)==D: newPw[ctx]=newPe[ctx]
    else:
     child=path[len(ctx)+1] if len(ctx)+1<len(path) else None
     ssum=nodes[ctx][4]
     if child is not None: ssum+=newPw[child]-nodes[child][3]
     newPw[ctx]=logaddexp(math.log(w)+newPe[ctx],math.log(1-w)+ssum)
   bits.append(-(newPw[()]-before)/math.log(2))
   for j,ctx in enumerate(path):
    nd=nodes[ctx]
    if j>0:
     parent=path[j-1]; nodes[parent][4]+=newPw[ctx]-nd[3]
    nd[0][tok]+=1; nd[1]+=1; nd[2]=newPe[ctx]; nd[3]=newPw[ctx]
  return sum(bits),bits,nodes
 Bctw0,cbits0,nodes0=ctw(x)
 base=Bctw0/N if N else 0.0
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
 # per-depth KT only
 kt_bits={0:0.0,1:0.0,2:0.0}
 _cnt={0:{():collections.Counter()},1:{},2:{}}
 for t,tok in enumerate(x):
  for d in (0,1,2):
   ctx=tuple(x[t-d:t]) if t>=d and d else ()
   dd=_cnt[d].setdefault(ctx,collections.Counter())
   T=sum(dd.values())
   kt_bits[d]+=-math.log2((dd.get(tok,0)+0.5)/(T+0.5*V)) if V else 0.0
  for d in (0,1,2):
   ctx=tuple(x[t-d:t]) if t>=d and d else ()
   _cnt[d].setdefault(ctx,collections.Counter())[tok]+=1
 root=nodes0[()]
 we=math.exp(math.log(0.5)+root[2]-root[3])
 pt=[2**(-b) for b in cbits0]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Bctw0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0)
  +tuple(v for d in (0,1,2) for v in (kt_bits[d]/N if N else 0.0,
   kt_bits[d]/N-base if N else 0.0,(kt_bits[d]/N)/base if N and base else 0.0))
  +(we,1-we,
   sum(cbits0)/N if N else 0.0,med7(sorted(cbits0)) if cbits0 else 0.0,
   math.sqrt(sum((b-base)**2 for b in cbits0)/N) if N else 0.0,
   min(cbits0) if cbits0 else 0.0,max(cbits0) if cbits0 else 0.0,
   sum(pt)/N if N else 0.0,med7(sorted(pt)) if pt else 0.0,
   min(pt) if pt else 0.0,max(pt) if pt else 0.0,
   Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
   Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
   B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
   Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
   Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0,Bppm0)
 comp_rows=[tuple(r12(v) for v in (Bctw0-Tx,Bctw0/Tx if Tx else 0.0,Tx-Bctw0)) for Tx in totals]
 dist=sorted(collections.Counter(math.floor(b) for b in cbits0).items())
 maxb=max(cbits0) if cbits0 else 0.0; minb=min(cbits0) if cbits0 else 0.0
 cw_top=([(x[i],r12(cbits0[i])) for i in range(min(10,N))],
  [(x[i],r12(cbits0[i])) for i in range(max(0,N-10),N)])
 cw_bot=((sum(1 for b in cbits0 if b==maxb),
   sorted(set(x[i] for i in range(N) if cbits0[i]==maxb))[:10]),
  (sum(1 for b in cbits0 if b==minb),
   sorted(set(x[i] for i in range(N) if cbits0[i]==minb))[:10]))
 inv=[]
 for d in (0,1,2):
  nds=[nd for ctx,nd in nodes0.items() if len(ctx)==d]
  inv.append(tuple(r12(v) for v in (len(nds),
   sum(nd[1] for nd in nds)/len(nds) if nds else 0.0,
   max((nd[1] for nd in nds),default=0),
   sum(len(nd[0]) for nd in nds)/len(nds) if nds else 0.0,
   max((len(nd[0]) for nd in nds),default=0),
   sum(1 for nd in nds if nd[1]==1)/len(nds) if nds else 0.0)))
 def top_ctx(d):
  items=sorted(((ctx,nd) for ctx,nd in nodes0.items() if len(ctx)==d),
   key=lambda kv:(-kv[1][1],kv[0]))[:10]
  out=[]
  for ctx,nd in items:
   wed=1.0 if d==2 else math.exp(math.log(0.5)+nd[2]-nd[3])
   out.append((ctx,nd[1],len(nd[0]),r12(wed)))
  return out
 max_ids=(inv,len(nodes0),top_ctx(2)); min_ids=top_ctx(1)
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  cum=sum(cbits0[:k])
  row=[k,cum,cum/k if k else 0.0]
  row+=[cum-prev,cum/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cum
 merges=pref
 def var_row(seq,**kw):
  B2,b2,_=ctw(seq,**kw)
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,
   (B2/n-Hbits) if n else 0.0,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,D=0),var_row(x,D=1),var_row(x,D=3),var_row(x,D=4),
  var_row(x,alpha=0.1),var_row(x,alpha=0.25),var_row(x,alpha=1.0),
  var_row(x,alpha=2.0),var_row(x,alpha=1/V),
  var_row(x,w=0.25),var_row(x,w=0.75),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<=2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Bctw0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Bctw0/(2*N) if N else 0.0))]
 dd+=[var_row(x,Vkt=v) for v in (V1,V+V1,2*V)]
 dd+=[tuple(r12(v) for v in (V1,math.ceil(math.log2(V1)) if V1>1 else 0)),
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
 ent_comps=[(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
  ib=sum(cbits0[i] for i in range(N) if x[i] in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/Bctw0) if Bctw0 else 0.0,
   r12(sum(-math.log2(ps[v]) for v in ids_k)/len(ids_k)) if ids_k else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(cbits0[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/Bctw0) if Bctw0 else 0.0,
  r12(sum(-math.log2(ps[v]) for v in ids_g)/len(ids_g)) if ids_g else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   B2,b2,_=ctw(seq2)
   return Hb2,B2/N2 if N2 else 0.0,0.0,0.0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),r12(sum(cbits0[i] for i in range(N) if x[i]==v)/f),r12(term),r12(term/H) if H else 0.0,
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 2236.674056797218, 6.282792294374, 0.218906522651, 1.036100040616, 0.965157765466, 6.541897298175, 0.2591050038, 1.04124042172, 6.277236456996, -0.005555837379, 0.999115705706, 6.545863761985, 0.263071467611, 1.041871743531, 0.0, 1.0, 6.282792294374, 6.643856189775, 1.3801477591, 0.985644707023, 9.198684842411, 0.020995178617, 0.01, 0.00170184476, 0.505, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764), [(-255.325943202782, 0.897541756339, 255.325943202782), (-611.325943202782, 0.785349036797, 611.325943202782), (60.674056797218, 1.02788329816, -60.674056797218), (77.93072206374, 1.036100040616, -77.93072206374), (75.93072206374, 1.035141018761, -75.93072206374), (-583.325943202782, 0.793146828651, 583.325943202782), (99.872482729802, 1.046739240527, -99.872482729802), (-134.85603751587, 0.943135430649, 134.85603751587)], [(0, 2), (3, 2), (4, 71), (5, 66), (6, 139), (7, 30), (8, 28), (9, 18)], ([('EXPECTED_SUBSCRIBE', 0.985644707023), ('EXPECTED_PUBLISH', 0.999719946609), ('EXPECTED_SUBSCRIBE', 6.64332854457), ('ROS2_ARTIFACT_NAMES', 6.644181856337), ('ROS2_ARTIFACT_SUFFIXES', 6.64391263077), ('REQUIRED', 6.643920329949), ('read', 6.643924914555), ('root', 6.643926525542), ('Path', 6.64392548945), ('rel', 6.643922262481)], [('errors', 6.658070048995), ('error', 7.141344311718), ('errors', 6.643856189775), ('print', 4.868307980002), ('error', 6.736817439694), ('print', 6.658070048995), ('__name__', 6.713949254357), ('exit', 6.643856189775), ('sys', 6.643856189775), ('main', 6.643856189775)]), ((1, ['needle']), (1, ['EXPECTED_SUBSCRIBE'])), ([(1, 356.0, 356, 100.0, 100, 0.0), (100, 3.55, 23, 2.77, 14, 0.32), (276, 1.282608695652, 8, 1.20652173913, 6, 0.836956521739)], 377, [(('append', 'warnings'), 8, 6, 1.0), (('append', 'errors'), 6, 4, 1.0), (('list', 'str'), 6, 6, 1.0), (('read', 'root'), 6, 2, 1.0), (('root', 'REQUIRED'), 5, 5, 1.0), (('Path', 'tmp'), 3, 3, 1.0), (('_', 'check'), 3, 3, 1.0), (('errors', '_'), 3, 1, 1.0), (('errors', 'print'), 3, 2, 1.0), (('errors', 'sorted'), 3, 3, 1.0)]), [(('errors',), 23, 14, 0.994265024861), (('append',), 16, 4, 0.999999969061), (('rel',), 16, 13, 0.763214687266), (('root',), 15, 6, 0.992766489105), (('str',), 13, 10, 0.938826308705), (('warnings',), 13, 11, 0.299182260425), (('REQUIRED',), 11, 11, 0.306587789915), (('ok',), 9, 6, 0.936572084046), (('sorted',), 9, 8, 0.621306614324), (('Path',), 8, 6, 0.903187418632)], [(1, 0.985644707023, 0.985644707023, 0.0, 0.0), (2, 1.985364653632, 0.992682326816, 0.999719946609, 2.014280236565), (4, 15.272875054538, 3.818218763634, 13.287510400906, 7.692730414335), (8, 41.848559455353, 5.231069931919, 26.575684400815, 2.740057736734), (16, 95.03987276974, 5.939992048109, 53.191313314387, 2.271042874753), (32, 192.687113213582, 6.021472287924, 97.647240443842, 2.027434460907), (64, 383.031992275473, 5.984874879304, 190.344879061891, 1.987844365341), (128, 765.656591162366, 5.981692118456, 382.624598886894, 1.998936398534), (256, 1597.519846047561, 6.240311898623, 831.863254885195, 2.086470441823), (356, 2236.674056797218, 6.282792294374, 639.154210749657, 1.400091562137)], [(6.541897298175, 0.478011526451, 0.2591050038, 1.04124042172), (6.261382928373, 0.197497156649, -0.021409366002, 0.996592380426), (6.278275080654, 0.214389308931, -0.00451721372, 0.999281018135), (6.264897129874, 0.201011358151, -0.0178951645, 0.997151717953), (6.082528153336, 0.018642381612, -0.200264141039, 0.968124978249), (6.180707254894, 0.116821483171, -0.10208503948, 0.983751645018), (6.384612141113, 0.32072636939, 0.101819846739, 1.016206145607), (6.43809984133, 0.374214069607, 0.155307546956, 1.024719510001), (6.185127882641, 0.121242110918, -0.097664411733, 0.984455253786), (6.314556145628, 0.250670373905, 0.031763851254, 1.005055690172), (6.266129267037, 0.202243495314, -0.016663027337, 0.997347830939), (6.284248967992, 0.220363196269, 0.001456673618, 1.000231851309), (5.695430337449, -0.368455434274, -0.587361956925, 0.90651259354), (5.71208871699, -0.351797054733, -0.570703577384, 0.909164022835), (4.939065722612, -1.124820049111, -1.343726571762, 0.78612589613), (4.589949510557, -1.473936261166, -1.692842783817, 0.730558849553), (6.070368392106, 0.006482620383, -0.212423902268, 0.966189571083), (6.300856120185, 0.236970348461, 0.018063825811, 1.002875127008)], 0.5979897507806657, [], [(6.12324929972, -0.159542994654, 0.974606355394, 6.074688480582, 0.010802708859, -0.170345703513, 8), (6.101408450704, -0.18138384367, 0.97113005887, 6.053033618081, -0.010852153643, -0.170531690027, 8)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.597715616797, 1.098569735529, 0.378809094146, 1.060293111151, 8.002978843865), (-4.061076782959, 0.330284748783, -4.27998330561, 0.318776890103, -54.374874378416), (-0.061634159174, 0.989835864082, -0.280540681825, 0.955347770755, -0.825236714702), (-5.178731710099, 0.145971427389, -5.39763823275, 0.140885456681, -69.339463700301), (1.857462542883, 1.306315556197, 1.638556020233, 1.260800603213, 24.870077033685), (-1.183196576925, 0.804878155449, -1.402103099576, 0.776834401985, -15.842144503458), (0.048473778839, 1.007993847619, -0.170432743812, 0.972873089571, 0.649028761547), (-6.015411992885, 0.007993847619, -6.234318515536, 0.007715324105, -80.542006203878), (0.458586138389, 1.075625787763, 0.239679615738, 1.038148581794, 6.140135978523), (0.936114228277, 1.154375307108, 0.717207705626, 1.114154291917, 12.533890957192), (-0.0, 1.0, -0.218906522651, 0.965157765466, -0.0), (0.005617977528, 1.000926464933, -0.213288545123, 0.966051950291, 0.075220646808), (0.478011526451, 1.078829243235, 0.2591050038, 1.04124042172, 6.400227843829), (-0.552504742093, 0.908886024095, -0.771411264744, 0.877218404079, -7.397638003508), (0.209358937095, 1.034525541044, -0.009547585556, 0.998480359511, 2.803164410067), (-0.200160245632, 0.96699142214, -0.419066768283, 0.933299280217, -2.68000059922), (0.185427390534, 1.030578971556, -0.033479132117, 0.994671297323, 2.48273834883), (0.105689165948, 1.017429280486, -0.113217356703, 0.981979770873, 1.415101321329), (0.0, 1.0, -0.218906522651, 0.965157765466, 0.0), (0.132422115864, 1.021837831524, -0.086484406787, 0.986234718142, 1.773036142836), (-0.386176480156, 0.936315343875, -0.605083002807, 0.903692025065, -5.170623142241), (0.323094682086, 1.05328178898, 0.104188159435, 1.016583097857, 4.326003592074), (-0.179917979484, 0.970329589597, -0.398824502135, 0.936521138461, -2.408971328464), (0.068375938267, 1.011275927819, -0.150530584384, 0.976040814763, 0.915504249847), (-0.03606102124, 0.994053149647, -0.254967543891, 0.959418116668, -0.482830934911), (-0.165055669796, 0.972780544356, -0.383962192447, 0.938886696479, -2.209975774957), (0.194371837518, 1.03205400709, -0.024534685133, 0.996094939323, 2.602498010404), (0.20059945091, 1.033081007536, -0.018307071741, 0.997086156778, 2.685881239524), (0.182542676731, 1.030103251216, -0.03636384592, 0.994212152142, 2.444114122042), (0.286619376895, 1.047266618747, 0.067712854244, 1.010777509596, 3.837625695358), (0.23295597089, 1.038416945777, 0.014049448239, 1.002236179008, 3.119111587846), (0.300947414782, 1.049629466338, 0.082040892131, 1.013058030297, 4.029467736727), (-5.989199129604, 0.012316630776, -6.208105652255, 0.011887491838, -80.191034965426), (0.283846761709, 1.046809384674, 0.064940239058, 1.010336206581, 3.80050238779), (-6.032763373653, 0.005132418261, -6.251669896304, 0.004953593341, -80.774328614906), (-4.652313128904, 0.232783514723, -4.871219651555, 0.224672816907, -62.291100482196), (-0.529216437397, 0.912726516079, -0.748122960047, 0.88092508474, -7.085824484574), (-5.970677946048, 0.015370973198, -6.189584468699, 0.014835414145, -79.94304974302)], [(55.363120125424, 1.827578215845, 44.401848827098, 1.570285220725), (53.768917226873, 1.803747774434, 42.807645928547, 1.549809714054), (64.253372458864, 1.960471361098, 53.292101160538, 1.684469193875), (114.682513718101, 2.71429554325, 103.721242419775, 2.332167312618), (80.511444023072, 2.203500038451, 69.550172724746, 1.893283425163), (54.102250560206, 1.808730503093, 43.140979261881, 1.554090956358), (54.102250560206, 1.808730503093, 43.140979261881, 1.554090956358), (65.012362919757, 1.971816891662, 54.051091621431, 1.694217460084), (74.026225872756, 2.106557791445, 63.06495457443, 1.809989054275), (48.870747454563, 1.730529021736, 37.909476156238, 1.48689895913), (42.978793770083, 1.642455002298, 32.017522471757, 1.411224315028), (-50.046486925309, 0.251895805996, -61.007758223635, 0.216433013859), (-61.597760039762, 0.079225227222, -72.559031338087, 0.068071616491), (-66.616850563389, 0.004198928645, -77.578121861715, 0.003607788458)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.108349642665, 8.475733430966), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.150715242025, 7.475733430966), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.130946593586, 6.890770930245), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.119007580003, 6.475733430966), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.098204765687, 6.153805336079), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.014894042362, 5.890770930245), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.039143080368, 5.668378508909), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.044350908424, 5.475733430966), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.048142229408, 5.305808429524), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.246245915472, 4.57705291574)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, 4.671039365456, 0.059908607, 0.014253212128, 6.281548887871, -0.001243406503, 0.99980209333, 6.063201619417, -0.000684152306, 0.0, -6.282792294374, 0.0, -0.001243406503, 6.268350824796, -0.014441469578, 0.997701424955, 6.042198655586, -0.021687116137, 0.0, -6.282792294374, 0.0, -0.014441469578), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, 4.481770530015, 0.050434116514, 0.011999079885, 6.284125339019, 0.001333044645, 1.000212173916, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, 0.001333044645, 6.267206621047, -0.015585673327, 0.997519307882, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.015585673327), ('Path', 8, 0.022471910112, 5.475733430966, 6.400320917871, 0.085291891892, 0.020292300035, 6.279973228053, -0.002819066321, 0.999551303594, 6.065282957646, 0.001397185922, 0.0, -6.282792294374, 0.0, -0.002819066321, 6.270368278611, -0.012424015763, 0.998022532788, 6.044616580071, -0.019269191652, 0.0, -6.282792294374, 0.0, -0.012424015763), ('REQUIRED', 11, 0.030898876404, 5.016301812329, 5.336492697104, 0.107436488872, 0.025560852487, 6.281533363989, -0.001258930385, 0.999799622473, 6.066651834577, 0.002766062854, 0.0, -6.282792294374, 0.0, -0.001258930385, 6.283979059132, 0.001186764757, 1.000188891293, 6.052006120113, -0.01187965161, 0.0, -6.282792294374, 0.0, 0.001186764757), ('_', 3, 0.008426966292, 6.890770930245, 6.769785620164, 0.040249874513, 0.009576086447, 6.290194966931, 0.007402672556, 1.001178245629, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, 0.007402672556, 6.268950614198, -0.013841680177, 0.997796890375, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.013841680177), ('append', 16, 0.044943820225, 4.475733430966, 4.852191052649, 0.139431101511, 0.033172880603, 6.290452032341, 0.007659737967, 1.001219161419, 6.0682354239, 0.004349652177, 0.0, -6.282792294374, 0.0, 0.007659737967, 6.344334436303, 0.061542141928, 1.009795348795, 6.072279857636, 0.008394085913, 0.0, -6.282792294374, 0.0, 0.061542141928), ('args', 4, 0.011235955056, 6.475733430966, 6.429546218867, 0.050434116514, 0.011999079885, 6.281660857384, -0.00113143699, 0.999819914946, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.00113143699, 6.269125418, -0.013666876375, 0.997824713004, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.013666876375), ('artifacts', 4, 0.011235955056, 6.475733430966, 7.028727136416, 0.050434116514, 0.011999079885, 6.279694574613, -0.003097719761, 0.999506951748, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.003097719761, 6.259807326992, -0.022984967382, 0.996341599992, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.022984967382), ('base', 5, 0.01404494382, 6.153805336079, 7.013741790048, 0.059908607, 0.014253212128, 6.281629444846, -0.001162849529, 0.999814915172, 6.063201619417, -0.000684152306, 0.0, -6.282792294374, 0.0, -0.001162849529, 6.268010254846, -0.014782039529, 0.997647218174, 6.042198655586, -0.021687116137, 0.0, -6.282792294374, 0.0, -0.014782039529), ('bool', 3, 0.008426966292, 6.890770930245, 7.068593373078, 0.040249874513, 0.009576086447, 6.281696299243, -0.001095995131, 0.999825556046, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095995131, 6.260483638038, -0.022308656336, 0.996449244971, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.022308656336), ('check', 5, 0.01404494382, 6.153805336079, 6.090016764486, 0.059908607, 0.014253212128, 6.284303151398, 0.001510857024, 1.000240475405, 6.063201619417, -0.000684152306, 0.0, -6.282792294374, 0.0, 0.001510857024, 6.277243537458, -0.005548756917, 0.999116832667, 6.042198655586, -0.021687116137, 0.0, -6.282792294374, 0.0, -0.005548756917), ('documented', 3, 0.008426966292, 6.890770930245, 6.83978201879, 0.040249874513, 0.009576086447, 6.281697088126, -0.001095206248, 0.999825681608, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095206248, 6.265873453221, -0.016918841153, 0.997307114359, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.016918841153), ('dst', 3, 0.008426966292, 6.890770930245, 7.788467118655, 0.040249874513, 0.009576086447, 6.281697088126, -0.001095206248, 0.999825681608, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095206248, 6.262097629476, -0.020694664898, 0.996706135755, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.020694664898), ('errors', 23, 0.064606741573, 3.952171474909, 5.262754702837, 0.176986066975, 0.04210780525, 6.283096865415, 0.000304571041, 1.000048477019, 6.069750320557, 0.005864548834, 0.0, -6.282792294374, 0.0, 0.000304571041, 6.30861258576, 0.025820291386, 1.004109684067, 6.113384848449, 0.049499076726, 0.0, -6.282792294374, 0.0, 0.025820291386), ('failures', 5, 0.01404494382, 6.153805336079, 6.954974297163, 0.059908607, 0.014253212128, 6.281519826814, -0.001272467561, 0.999797467829, 6.063201619417, -0.000684152306, 0.0, -6.282792294374, 0.0, -0.001272467561, 6.276256136981, -0.006536157393, 0.99895967317, 6.042198655586, -0.021687116137, 0.0, -6.282792294374, 0.0, -0.006536157393), ('findall', 3, 0.008426966292, 6.890770930245, 6.615953138904, 0.040249874513, 0.009576086447, 6.293659307093, 0.010867012719, 1.00172964698, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, 0.010867012719, 6.276817505655, -0.005974788719, 0.999049023358, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.005974788719), ('list', 7, 0.019662921348, 5.668378508909, 5.885676189406, 0.077256022676, 0.018380438714, 6.288238190333, 0.005445895959, 1.000866795479, 6.064700405264, 0.000814633541, 0.0, -6.282792294374, 0.0, 0.005445895959, 6.284749272625, 0.001956978251, 1.000311482245, 6.043168377395, -0.020717394328, 0.0, -6.282792294374, 0.0, 0.001956978251), ('main', 5, 0.01404494382, 6.153805336079, 6.618486307893, 0.059908607, 0.014253212128, 6.281662027818, -0.001130266556, 0.999820101238, 6.063201619417, -0.000684152306, 0.0, -6.282792294374, 0.0, -0.001130266556, 6.258132901839, -0.024659392535, 0.996075090282, 6.042198655586, -0.021687116137, 0.0, -6.282792294374, 0.0, -0.024659392535), ('missing', 4, 0.011235955056, 6.475733430966, 6.704431955714, 0.050434116514, 0.011999079885, 6.281662027818, -0.001130266556, 0.999820101238, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.001130266556, 6.264725613497, -0.018066680877, 0.997124418566, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.018066680877), ('name', 4, 0.011235955056, 6.475733430966, 7.426815666597, 0.050434116514, 0.011999079885, 6.281662027818, -0.001130266556, 0.999820101238, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.001130266556, 6.260731812288, -0.022060482086, 0.9964887456, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.022060482086), ('needle', 3, 0.008426966292, 6.890770930245, 7.514437374732, 0.040249874513, 0.009576086447, 6.281697088126, -0.001095206248, 0.999825681608, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095206248, 6.263143822242, -0.019648472132, 0.996872652921, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.019648472132), ('ok', 9, 0.025280898876, 5.305808429524, 6.554602516763, 0.092975717364, 0.022120404542, 6.285246675378, 0.002454381003, 1.000390651304, 6.065792280089, 0.001906508366, 0.0, -6.282792294374, 0.0, 0.002454381003, 6.283082488022, 0.000290193648, 1.000046188643, 6.046606141692, -0.017279630031, 0.0, -6.282792294374, 0.0, 0.000290193648), ('parser', 4, 0.011235955056, 6.475733430966, 6.402753069035, 0.050434116514, 0.011999079885, 6.281660857384, -0.00113143699, 0.999819914946, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.00113143699, 6.26750277101, -0.015289523364, 0.99756644456, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.015289523364), ('path', 8, 0.022471910112, 5.475733430966, 5.999494865496, 0.085291891892, 0.020292300035, 6.28142538762, -0.001366906754, 0.999782436425, 6.065282957646, 0.001397185922, 0.0, -6.282792294374, 0.0, -0.001366906754, 6.266575601029, -0.016216693345, 0.997418871644, 6.044616580071, -0.019269191652, 0.0, -6.282792294374, 0.0, -0.016216693345), ('print', 7, 0.019662921348, 5.668378508909, 6.621511291062, 0.077256022676, 0.018380438714, 6.292396157335, 0.009603862961, 1.001528597877, 6.064700405264, 0.000814633541, 0.0, -6.282792294374, 0.0, 0.009603862961, 6.267605075005, -0.015187219369, 0.997582727765, 6.043168377395, -0.020717394328, 0.0, -6.282792294374, 0.0, -0.015187219369), ('published', 3, 0.008426966292, 6.890770930245, 6.579482189377, 0.040249874513, 0.009576086447, 6.281697088126, -0.001095206248, 0.999825681608, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095206248, 6.265873453221, -0.016918841153, 0.997307114359, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.016918841153), ('rcl_hits', 4, 0.011235955056, 6.475733430966, 7.081779587747, 0.050434116514, 0.011999079885, 6.277135797047, -0.005656497327, 0.999099684175, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.005656497327, 6.256343196217, -0.026449098158, 0.995790231967, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.026449098158), ('re', 5, 0.01404494382, 6.153805336079, 6.223586807811, 0.059908607, 0.014253212128, 6.288083477616, 0.005291183242, 1.000842170645, 6.063201619417, -0.000684152306, 0.0, -6.282792294374, 0.0, 0.005291183242, 6.277322381388, -0.005469912986, 0.999129381853, 6.042198655586, -0.021687116137, 0.0, -6.282792294374, 0.0, -0.005469912986), ('read', 6, 0.016853932584, 5.890770930245, 5.552186358697, 0.068817493173, 0.016372778094, 6.291125121402, 0.008332827028, 1.001326293571, 6.064019912531, 0.000134140808, 0.0, -6.282792294374, 0.0, 0.008332827028, 6.296971977614, 0.01417968324, 1.002256907848, 6.042331135586, -0.021554636137, 0.0, -6.282792294374, 0.0, 0.01417968324), ('read_text', 3, 0.008426966292, 6.890770930245, 6.82224342828, 0.040249874513, 0.009576086447, 6.281697088126, -0.001095206248, 0.999825681608, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095206248, 6.265873453221, -0.016918841153, 0.997307114359, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.016918841153), ('rel', 16, 0.044943820225, 4.475733430966, 5.0360289208, 0.139431101511, 0.033172880603, 6.284072435504, 0.001280141129, 1.000203753533, 6.0682354239, 0.004349652177, 0.0, -6.282792294374, 0.0, 0.001280141129, 6.261322369756, -0.021469924618, 0.99658274162, 6.072279857636, 0.008394085913, 0.0, -6.282792294374, 0.0, -0.021469924618), ('replace', 3, 0.008426966292, 6.890770930245, 7.358689196241, 0.040249874513, 0.009576086447, 6.281697088126, -0.001095206248, 0.999825681608, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095206248, 6.265873453221, -0.016918841153, 0.997307114359, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.016918841153), ('root', 15, 0.042134831461, 4.568842835358, 5.019921198848, 0.133435977377, 0.031746545051, 6.296940806707, 0.014148512333, 1.002251946534, 6.067964294208, 0.004078522485, 0.0, -6.282792294374, 0.0, 0.014148512333, 6.311483964417, 0.028691670043, 1.00456670676, 6.067544621821, 0.003658850097, 0.0, -6.282792294374, 0.0, 0.028691670043), ('s', 5, 0.01404494382, 6.153805336079, 6.358565000457, 0.059908607, 0.014253212128, 6.284223198112, 0.001430903738, 1.000227749649, 6.063201619417, -0.000684152306, 0.0, -6.282792294374, 0.0, 0.001430903738, 6.266159062559, -0.016633231815, 0.997352573341, 6.042198655586, -0.021687116137, 0.0, -6.282792294374, 0.0, -0.016633231815), ('sdf', 4, 0.011235955056, 6.475733430966, 6.640012094776, 0.050434116514, 0.011999079885, 6.281660857384, -0.00113143699, 0.999819914946, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.00113143699, 6.26750277101, -0.015289523364, 0.99756644456, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.015289523364), ('self_test', 3, 0.008426966292, 6.890770930245, 7.426386804646, 0.040249874513, 0.009576086447, 6.284453005804, 0.00166071143, 1.000264326967, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, 0.00166071143, 6.268644362778, -0.014147931596, 0.997748145899, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.014147931596), ('set', 3, 0.008426966292, 6.890770930245, 6.603760241114, 0.040249874513, 0.009576086447, 6.289293726688, 0.006501432314, 1.001034799817, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, 0.006501432314, 6.276817505655, -0.005974788719, 0.999049023358, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.005974788719), ('shutil', 3, 0.008426966292, 6.890770930245, 7.194477854222, 0.040249874513, 0.009576086447, 6.281696299243, -0.001095995131, 0.999825556046, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095995131, 6.27032154749, -0.012470746884, 0.998015094834, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.012470746884), ('sorted', 9, 0.025280898876, 5.305808429524, 5.409672544679, 0.092975717364, 0.022120404542, 6.287875094562, 0.005082800188, 1.000809003378, 6.065792280089, 0.001906508366, 0.0, -6.282792294374, 0.0, 0.005082800188, 6.257114773284, -0.025677521091, 0.995913039953, 6.046606141692, -0.017279630031, 0.0, -6.282792294374, 0.0, -0.025677521091), ('str', 13, 0.036516853933, 4.775293712825, 5.096796905681, 0.120870106332, 0.028756924118, 6.286716456422, 0.003924162048, 1.000624588855, 6.067360847171, 0.003475075448, 0.0, -6.282792294374, 0.0, 0.003924162048, 6.29405086128, 0.011258566906, 1.001791968663, 6.05905587301, -0.004829898713, 0.0, -6.282792294374, 0.0, 0.011258566906), ('subscribed', 3, 0.008426966292, 6.890770930245, 6.354754348894, 0.040249874513, 0.009576086447, 6.281697088126, -0.001095206248, 0.999825681608, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095206248, 6.265873453221, -0.016918841153, 0.997307114359, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.016918841153), ('target', 3, 0.008426966292, 6.890770930245, 6.691470193034, 0.040249874513, 0.009576086447, 6.281697088126, -0.001095206248, 0.999825681608, 6.060793864566, -0.003091907158, 0.0, -6.282792294374, 0.0, -0.001095206248, 6.265873453221, -0.016918841153, 0.997307114359, 6.044649361406, -0.019236410317, 0.0, -6.282792294374, 0.0, -0.016918841153), ('tmp', 4, 0.011235955056, 6.475733430966, 7.033386256139, 0.050434116514, 0.011999079885, 6.281658537127, -0.001133757247, 0.999819545642, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.001133757247, 6.269867710832, -0.012924583542, 0.997942859968, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.012924583542), ('warnings', 13, 0.036516853933, 4.775293712825, 5.481413504956, 0.120870106332, 0.028756924118, 6.277027589815, -0.005764704559, 0.999082461382, 6.067360847171, 0.003475075448, 0.0, -6.282792294374, 0.0, -0.005764704559, 6.292803752617, 0.010011458243, 1.001593472739, 6.05905587301, -0.004829898713, 0.0, -6.282792294374, 0.0, 0.010011458243), ('work', 4, 0.011235955056, 6.475733430966, 7.316069173165, 0.050434116514, 0.011999079885, 6.281662027818, -0.001130266556, 0.999820101238, 6.062174780046, -0.001710991677, 0.0, -6.282792294374, 0.0, -0.001130266556, 6.264725613497, -0.018066680877, 0.997124418566, 6.042903872357, -0.020981899366, 0.0, -6.282792294374, 0.0, -0.018066680877)], (45, (-0.009357054495, -0.015187219369, -0.026449098158, 0.061542141928), (0.001124208576, -0.001095206248, -0.005764704559, 0.014148512333)), ((0, 31, 5, 3, 6, 0), ([], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', '_', 'args', 'artifacts', 'base', 'bool', 'documented', 'dst', 'main', 'missing', 'name', 'needle', 'parser', 'path', 'print', 'published', 'rcl_hits', 'read_text', 'rel', 'replace', 's', 'sdf', 'self_test', 'shutil', 'sorted', 'subscribed', 'target', 'tmp', 'work'], ['check', 'failures', 'findall', 're', 'set'], ['REQUIRED', 'list', 'ok'], ['append', 'errors', 'read', 'root', 'str', 'warnings'], []), [('errors', 23, 0.025820291386, 0.000304571041), ('append', 16, 0.061542141928, 0.007659737967), ('rel', 16, -0.021469924618, 0.001280141129), ('root', 15, 0.028691670043, 0.014148512333), ('str', 13, 0.011258566906, 0.003924162048), ('warnings', 13, 0.010011458243, -0.005764704559), ('REQUIRED', 11, 0.001186764757, -0.001258930385), ('ok', 9, 0.000290193648, 0.002454381003), ('sorted', 9, -0.025677521091, 0.005082800188), ('Path', 8, -0.012424015763, -0.002819066321)], [('_', 3, -0.013841680177, 0.007402672556), ('bool', 3, -0.022308656336, -0.001095995131), ('documented', 3, -0.016918841153, -0.001095206248), ('dst', 3, -0.020694664898, -0.001095206248), ('findall', 3, -0.005974788719, 0.010867012719), ('needle', 3, -0.019648472132, -0.001095206248), ('published', 3, -0.016918841153, -0.001095206248), ('read_text', 3, -0.016918841153, -0.001095206248), ('replace', 3, -0.016918841153, -0.001095206248), ('self_test', 3, -0.014147931596, 0.00166071143)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-context-tree-weighting inventory")
 if any("identifier-context-tree-weighting" in t for t in md_texts): p.append("md identifier-context-tree-weighting anchor divergence")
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
  self.assertTrue(problems(src,["identifier-context-tree-weighting"]))
if __name__=="__main__": unittest.main()
