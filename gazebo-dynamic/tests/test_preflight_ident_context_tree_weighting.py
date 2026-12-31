import ast,collections,math,os,unittest
# Distinct case-sensitively; context-tree-weighting KT-estimator profile.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 4918.244506464374, 6.849922710953, 0.104838908447, 1.015543010512, 0.984694877173, 7.180860472394, 0.330937761441, 1.048312627077, 6.820364180404, -0.029558530549, 0.995684837363, 7.11889280911, 0.268970098157, 1.039266150803, 0.0, 1.0, 6.849922710953, 7.434628227637, 1.357516111931, 0.991684731788, 9.69639064266, 0.015489014232, 0.005780346821, 0.001205301139, 0.50289017341, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596), [(-825.755493535626, 0.856240338869, 825.755493535626), (-825.755493535626, 0.856240338869, 825.755493535626), (48.244506464374, 1.0099064695, -48.244506464374), (75.274336264977, 1.015543010512, -75.274336264977), (73.274336264977, 1.01512379513, -73.274336264977), (-1345.755493535626, 0.785160361824, 1345.755493535626), (441.6871469891, 1.09866670111, -441.6871469891), (61.475383314832, 1.012657670512, -61.475383314832)], [(0, 2), (2, 12), (3, 1), (4, 56), (5, 115), (6, 115), (7, 336), (8, 35), (9, 46)], ([('PASS', 0.991684731788), ('WARN', 0.999905244817), ('FAIL', 7.434630368928), ('REQUIRED_FILES', 7.434631331917), ('REQUIRED_MODULES', 7.434632183745), ('TOOLS', 7.434632902561), ('COLOUR_GROUPS', 7.434633473677), ('COLOUR_MIN_COUNT', 7.434633889829), ('dataclass', 7.434634150921), ('Check', 7.434634263364)], [('print', 7.434628227637), ('render_text', 7.450927910704), ('root', 6.447047486891), ('checks', 6.176871949429), ('strict', 8.005502733253), ('args', 6.479414593448), ('failed', 7.508223439301), ('__name__', 7.488452445167), ('SystemExit', 7.44289584362), ('main', 7.434628227637)]), ((1, ['tree']), (1, ['PASS'])), ([(1, 718.0, 718, 173.0, 173, 0.0), (173, 4.14450867052, 43, 2.93063583815, 18, 0.242774566474), (506, 1.415019762846, 21, 1.205533596838, 7, 0.788537549407)], 680, [(('checks', 'Check'), 21, 7, 1.0), (('append', 'checks'), 18, 1, 1.0), (('list', 'Check'), 7, 2, 1.0), (('Check', 'checks'), 6, 6, 1.0), (('g', 'b'), 6, 5, 1.0), (('r', 'g'), 6, 1, 1.0), (('Check', 'FAIL'), 5, 4, 1.0), (('add_argument', 'parser'), 5, 2, 1.0), (('root', 'Path'), 5, 4, 1.0), (('Check', 'PASS'), 4, 4, 1.0)]), [(('checks',), 43, 18, 0.999735375213), (('Check',), 33, 10, 0.993760209217), (('root',), 23, 14, 0.99986167601), (('append',), 22, 3, 1.0), (('str',), 21, 16, 0.711552448987), (('FAIL',), 19, 13, 0.935445978382), (('WARN',), 14, 10, 0.296494841238), (('PASS',), 13, 10, 0.038181149271), (('group',), 13, 9, 0.953709381377), (('Path',), 12, 10, 0.620692141148)], [(1, 0.991684731788, 0.991684731788, 0.0, 0.0), (2, 1.991589976605, 0.995794988302, 0.999905244817, 2.008289441962), (4, 16.86085167745, 4.215212919362, 14.869261700845, 8.466025575301), (8, 46.599384127261, 5.824923015908, 29.738532449812, 2.763762176355), (16, 106.084357847344, 6.630272365459, 59.484973720082, 2.276518452639), (32, 224.619006133706, 7.019343941678, 118.534648286363, 2.117362169991), (64, 423.619145947637, 6.619049155432, 199.00013981393, 1.885945242298), (128, 867.085528527266, 6.774105691619, 443.466382579629, 2.046851604376), (256, 1733.608873431344, 6.771909661841, 866.523344904078, 1.999351639942), (718, 4918.244506464374, 6.849922710953, 3184.63563303303, 2.836997769128)], [(7.180860472394, 0.435776669888, 0.330937761441, 1.048312627077), (6.811402302649, 0.066318500143, -0.038520408304, 0.994376519279), (6.849359552593, 0.104275750087, -0.00056315836, 0.999917786173), (6.848008221069, 0.102924418563, -0.001914489884, 0.999720509272), (6.481722279268, -0.263361523238, -0.368200431685, 0.94624750567), (6.679863007967, -0.065220794539, -0.170059702986, 0.975173485868), (7.011482645558, 0.266398843052, 0.161559934605, 1.023585658032), (7.105646699928, 0.360562897422, 0.255723988975, 1.037332390417), (6.345759577703, -0.399324224803, -0.50416313325, 0.926398712143), (6.886420181799, 0.141336379293, 0.036497470846, 1.005328158052), (6.827493924318, 0.082410121811, -0.022428786636, 0.996725687634), (6.847853204872, 0.102769402366, -0.002069506081, 0.999697878915), (6.4727340134, -0.272349789106, -0.377188697553, 0.944935335263), (6.435294302105, -0.309789500401, -0.414628408848, 0.939469622309), (5.542775995593, -1.202307806913, -1.30714671536, 0.809173508882), (4.562244960499, -2.182838842007, -2.287677750454, 0.666028676967), (6.238353964771, -0.506729837735, -0.611568746182, 0.910718883703), (6.805004818903, 0.059921016397, -0.04491789205, 0.993442569508)], 0.6107434329284556, [], [(6.78859527121, -0.061327439743, 0.991046988071, 6.750906410946, 0.00582260844, -0.067150048183, 9), (6.776847977685, -0.073074733268, 0.98933203536, 6.739247754887, -0.005836047619, -0.067238685649, 9)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.019218597424, 1.002849274818, -0.085620311023, 0.98750054349, 0.330707614289), (-4.94424814791, 0.266984919287, -5.049087056357, 0.262898682304, -85.079075928864), (-0.510324248919, 0.924341303405, -0.615163157366, 0.910194146223, -8.781500083184), (-5.945361966623, 0.118563661965, -6.05020087507, 0.116749030555, -102.305929445858), (1.979150180781, 1.293421140305, 1.874311272334, 1.273625170885, 34.056597376985), (-1.472593310173, 0.781679019373, -1.57743221862, 0.76971532597, -25.339925161621), (0.037646002508, 1.005581250524, -0.067192905939, 0.990190705972, 0.647800638229), (-6.707437799998, 0.005581250524, -6.812276708445, 0.005495828799, -115.419492064818), (0.491684999722, 1.072895313701, 0.386846091275, 1.056474519144, 8.460761711998), (1.254916197494, 1.186049014992, 1.150077289047, 1.167896389138, 21.594205480175), (0.0, 1.0, -0.104838908447, 0.984694877173, 0.0), (0.00278551532, 1.000412969713, -0.102053393127, 0.985101526333, 0.047932276526), (0.435776669888, 1.06460656126, 0.330937761441, 1.048312627077, 7.498708656262), (-0.424755749412, 0.937027357725, -0.529594657859, 0.922686038922, -7.30906410325), (0.117028987895, 1.017350264477, 0.012190079448, 1.001779593721, 2.013798225568), (-0.149010983907, 0.977908208664, -0.253849892354, 0.962941203417, -2.564134411302), (0.152263316386, 1.022573969552, 0.047424407939, 1.006923349349, 2.620099531505), (0.121880812774, 1.018069577242, 0.017041904327, 1.002487897316, 2.097286910775), (0.0, 1.0, -0.104838908447, 0.984694877173, 0.0), (0.118854667432, 1.017620932654, 0.014015758985, 1.002046119289, 2.045213948088), (-0.288570643003, 0.957217634139, -0.39340955145, 0.942567300676, -4.965633380939), (0.228275469108, 1.03384323691, 0.123436560661, 1.018020139185, 3.928092884478), (-0.15750412887, 0.976649047887, -0.262343037317, 0.96170131425, -2.71028179379), (0.092653593457, 1.013736462907, -0.01218531499, 0.998221101828, 1.594354060915), (-0.014538473218, 0.99784458227, -0.119377381665, 0.982572448376, -0.250173500568), (-0.146929002471, 0.978216875168, -0.251767910918, 0.963245145742, -2.528308325846), (0.212411400053, 1.031491291476, 0.107572491606, 1.015704190565, 3.655108945308), (0.172801912976, 1.025618942334, 0.067963004529, 1.009921718448, 2.973521278643), (0.158849406816, 1.023550397811, 0.054010498369, 1.007884833253, 2.733430915973), (0.19707867481, 1.029218121017, 0.092239766363, 1.013465811259, 3.391268204292), (0.170808028319, 1.025323336718, 0.065969119872, 1.009630637112, 2.939211135014), (0.290845648221, 1.043119649323, 0.186006739774, 1.027154574967, 5.004780959279), (-6.686970240576, 0.008615691611, -6.791809149024, 0.008483827392, -115.067292703047), (0.232103237456, 1.03441072702, 0.127264329009, 1.01857894379, 3.99395992518), (-6.722930859202, 0.003284309573, -6.82776976765, 0.003234042812, -115.686091782503), (-5.324541704921, 0.210604069449, -5.429380613368, 0.207380748299, -91.623048529806), (-0.719959631908, 0.893261573468, -0.824798540355, 0.879590095369, -12.388840194979), (-6.658682846018, 0.012809471167, -6.763521754465, 0.012613420638, -114.580532063726)], [(82.884477207213, 1.772681749895, 74.799181992865, 1.648432306665), (82.131415982723, 1.765661416482, 74.046120768375, 1.641904037052), (83.17769237595, 1.775415217214, 75.092397161603, 1.650974181898), (200.55717355848, 2.869672983902, 192.471878344133, 2.668534076411), (144.275553475717, 2.344993548647, 136.19025826137, 2.180630067827), (66.731415982723, 1.622096549461, 58.646120768375, 1.508401808062), (66.731415982723, 1.622096549461, 58.646120768375, 1.508401808062), (106.674312918656, 1.994459970698, 98.589017704309, 1.854665819312), (98.764746985081, 1.920723880994, 90.679451770734, 1.786097982788), (89.051457875514, 1.830172773243, 80.966162661166, 1.701893713506), (76.208520857169, 1.710445854724, 68.123225642822, 1.5905586019), (-81.114733810244, 0.243816495264, -89.200029024591, 0.226727097357), (-100.81228135932, 0.060188196918, -108.897576573668, 0.055969532199), (-107.027636942068, 0.002246203559, -115.112932156416, 0.00208876439)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.067750401609, 9.487840033823), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.155911615986, 8.487840033823), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.114939501891, 7.902877533102), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.107663514592, 7.487840033823), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.057427195343, 7.165911938936), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.040535472808, 6.902877533102), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.054976822348, 6.680485111765), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.034578136961, 6.487840033823), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.010837490957, 6.317915032381), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.066683344415, 6.165911938936), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.288696503091, 5.316421763366)], [('Check', 33, 0.045961002786, 4.443445914465, 4.553050517165, 0.14155814241, 0.030277641617, 6.852335110431, 0.002412399478, 1.00035217908, 6.748264499571, 0.003180697065, 0.0, -6.849922710953, 0.0, 0.002412399478, 6.949009969963, 0.09908725901, 1.014465456501, 6.788085771794, 0.043001969288, 0.0, -6.849922710953, 0.0, 0.09908725901), ('FAIL', 19, 0.026462395543, 5.239912520379, 6.042805539203, 0.096112230094, 0.020557289099, 6.851985224231, 0.002062513277, 1.000301100226, 6.747130562041, 0.002046759535, 0.0, -6.849922710953, 0.0, 0.002062513277, 6.851695664525, 0.001772953571, 1.000258828259, 6.747305510425, 0.002221707919, 0.0, -6.849922710953, 0.0, 0.001772953571), ('Optional', 3, 0.004178272981, 7.902877533102, 7.392716324868, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('PASS', 13, 0.018105849582, 5.787400315682, 6.143721969303, 0.072631981547, 0.015535136798, 6.851167165184, 0.001244454231, 1.0001816742, 6.746341431773, 0.001257629266, 0.0, -6.849922710953, 0.0, 0.001244454231, 6.838986302518, -0.010936408436, 0.99840342601, 6.736382627783, -0.008701174723, 0.0, -6.849922710953, 0.0, -0.010936408436), ('Path', 12, 0.016713091922, 5.902877533102, 5.595818850317, 0.068382667174, 0.014626257835, 6.848954357551, -0.000968353402, 0.999858632945, 6.746173559913, 0.001089757407, 0.0, -6.849922710953, 0.0, -0.000968353402, 6.842133231302, -0.007789479651, 0.998862836855, 6.735083262681, -0.010000539825, 0.0, -6.849922710953, 0.0, -0.007789479651), ('WARN', 14, 0.019498607242, 5.680485111765, 5.995514548557, 0.076774054808, 0.016421078134, 6.85228622133, 0.002363510376, 1.000345041904, 6.746496363775, 0.001412561269, 0.0, -6.849922710953, 0.0, 0.002363510376, 6.835971826356, -0.013950884598, 0.997963351532, 6.737846384011, -0.007237418495, 0.0, -6.849922710953, 0.0, -0.013950884598), ('action', 4, 0.005571030641, 7.487840033823, 5.804982899983, 0.028914625114, 0.006184502296, 6.857088445403, 0.00716573445, 1.001046104424, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, 0.00716573445, 6.847935115533, -0.001987595421, 0.999709836811, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.001987595421), ('add_argument', 5, 0.006963788301, 7.165911938936, 6.271751471774, 0.03458935694, 0.007398261487, 6.852215149244, 0.002292438291, 1.0003346663, 6.74428212096, -0.000801681546, 0.0, -6.849922710953, 0.0, 0.002292438291, 6.845911399642, -0.004011311311, 0.999414400501, 6.732050926176, -0.01303287633, 0.0, -6.849922710953, 0.0, -0.004011311311), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, 7.73520281985, 0.028914625114, 0.006184502296, 6.851272423393, 0.00134971244, 1.000197040536, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, 0.00134971244, 6.835501752775, -0.014420958178, 0.997894726877, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.014420958178), ('append', 22, 0.030640668524, 5.028408415186, 6.362096651321, 0.106795816915, 0.022842384166, 6.859679661437, 0.009756950484, 1.001424388405, 6.747433012532, 0.002349210026, 0.0, -6.849922710953, 0.0, 0.009756950484, 6.916296510487, 0.066373799534, 1.009689715101, 6.754449992292, 0.009366189786, 0.0, -6.849922710953, 0.0, 0.066373799534), ('arg', 3, 0.004178272981, 7.902877533102, 6.91524218741, 0.022887983066, 0.004895473597, 6.849084356762, -0.000838354191, 0.999877611146, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838354191, 6.839457959949, -0.010464751004, 0.998472281886, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464751004), ('args', 7, 0.009749303621, 6.680485111765, 7.34065421345, 0.045144729721, 0.009655933062, 6.849011101218, -0.000911609735, 0.999866916785, 6.745024197634, -5.9604872e-05, 0.0, -6.849922710953, 0.0, -0.000911609735, 6.836359231548, -0.013563479406, 0.998019907672, 6.731585511038, -0.013498291468, 0.0, -6.849922710953, 0.0, -0.013563479406), ('argv', 3, 0.004178272981, 7.902877533102, 7.494950011073, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('attrib', 3, 0.004178272981, 7.902877533102, 6.477658528058, 0.022887983066, 0.004895473597, 6.851824193699, 0.001901482745, 1.000277591854, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, 0.001901482745, 6.843556727762, -0.006365983191, 0.999070648902, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.006365983191), ('b', 7, 0.009749303621, 6.680485111765, 5.509723074011, 0.045144729721, 0.009655933062, 6.853802874506, 0.003880163553, 1.000566453625, 6.745024197634, -5.9604872e-05, 0.0, -6.849922710953, 0.0, 0.003880163553, 6.856733530912, 0.006810819959, 1.000994291505, 6.731585511038, -0.013498291468, 0.0, -6.849922710953, 0.0, 0.006810819959), ('base', 3, 0.004178272981, 7.902877533102, 6.974207576994, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('bool', 4, 0.005571030641, 7.487840033823, 7.461093998832, 0.028914625114, 0.006184502296, 6.852632443993, 0.00270973304, 1.000395585929, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, 0.00270973304, 6.840809942323, -0.00911276863, 0.998669653803, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.00911276863), ('c', 6, 0.008356545961, 6.902877533102, 6.929100270879, 0.039983649859, 0.008552038056, 6.854230416249, 0.004307705296, 1.000628869183, 6.744687273059, -0.000396529447, 0.0, -6.849922710953, 0.0, 0.004307705296, 6.843405095171, -0.006517615783, 0.999048512508, 6.731647477201, -0.013436325305, 0.0, -6.849922710953, 0.0, -0.006517615783), ('cand', 4, 0.005571030641, 7.487840033823, 6.766292125903, 0.028914625114, 0.006184502296, 6.847461556999, -0.002461153954, 0.999640703398, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.002461153954, 6.839064007436, -0.010858703517, 0.998414769921, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.010858703517), ('candidates', 4, 0.005571030641, 7.487840033823, 6.633794593375, 0.028914625114, 0.006184502296, 6.846563016217, -0.003359694736, 0.999509528081, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.003359694736, 6.832376781548, -0.017545929405, 0.997438521551, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.017545929405), ('check', 10, 0.013927576602, 6.165911938936, 6.918145384118, 0.059524853427, 0.012731674411, 6.851855344739, 0.001932633785, 1.000282139502, 6.745788837085, 0.000705034578, 0.0, -6.849922710953, 0.0, 0.001932633785, 6.839818909022, -0.010103801931, 0.998524975776, 6.733029712319, -0.012054090187, 0.0, -6.849922710953, 0.0, -0.010103801931), ('checks', 43, 0.059888579387, 4.061575279121, 5.573983545422, 0.168602488154, 0.03606211289, 6.848778237667, -0.001144473286, 0.999832921723, 6.748804313737, 0.003720511231, 0.0, -6.849922710953, 0.0, -0.001144473286, 6.934837093828, 0.084914382875, 1.012396400143, 6.826936892481, 0.081853089975, 0.0, -6.849922710953, 0.0, 0.084914382875), ('colour', 7, 0.009749303621, 6.680485111765, 6.675949273738, 0.045144729721, 0.009655933062, 6.84904429589, -0.000878415063, 0.999871762777, 6.745024197634, -5.9604872e-05, 0.0, -6.849922710953, 0.0, -0.000878415063, 6.843752278557, -0.006170432396, 0.999099196786, 6.731585511038, -0.013498291468, 0.0, -6.849922710953, 0.0, -0.006170432396), ('counts', 10, 0.013927576602, 6.165911938936, 7.056515650622, 0.059524853427, 0.012731674411, 6.851973275122, 0.002050564169, 1.000299355811, 6.745788837085, 0.000705034578, 0.0, -6.849922710953, 0.0, 0.002050564169, 6.844054717112, -0.005867993841, 0.999143348898, 6.733029712319, -0.012054090187, 0.0, -6.849922710953, 0.0, -0.005867993841), ('detail', 10, 0.013927576602, 6.165911938936, 6.910382326664, 0.059524853427, 0.012731674411, 6.845153854967, -0.004768855987, 0.999303808789, 6.745788837085, 0.000705034578, 0.0, -6.849922710953, 0.0, -0.004768855987, 6.832196178709, -0.017726532244, 0.997412155875, 6.733029712319, -0.012054090187, 0.0, -6.849922710953, 0.0, -0.017726532244), ('diffuse', 4, 0.005571030641, 7.487840033823, 7.19801767399, 0.028914625114, 0.006184502296, 6.849073605433, -0.00084910552, 0.999876041591, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.00084910552, 6.839932151705, -0.009990559248, 0.998541507741, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.009990559248), ('exc', 4, 0.005571030641, 7.487840033823, 7.472692840853, 0.028914625114, 0.006184502296, 6.849073605433, -0.00084910552, 0.999876041591, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.00084910552, 6.83860195468, -0.011320756274, 0.998347316203, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.011320756274), ('expected', 5, 0.006963788301, 7.165911938936, 7.149313697956, 0.03458935694, 0.007398261487, 6.849040387073, -0.00088232388, 0.999871192141, 6.74428212096, -0.000801681546, 0.0, -6.849922710953, 0.0, -0.00088232388, 6.838239556857, -0.011683154097, 0.998294410815, 6.732050926176, -0.01303287633, 0.0, -6.849922710953, 0.0, -0.011683154097), ('failed', 5, 0.006963788301, 7.165911938936, 6.90828950667, 0.03458935694, 0.007398261487, 6.855203747035, 0.005281036082, 1.000770962871, 6.74428212096, -0.000801681546, 0.0, -6.849922710953, 0.0, 0.005281036082, 6.844876810632, -0.005045900321, 0.999263363904, 6.732050926176, -0.01303287633, 0.0, -6.849922710953, 0.0, -0.005045900321), ('found', 3, 0.004178272981, 7.902877533102, 8.156345956012, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('g', 6, 0.008356545961, 6.902877533102, 5.668009242377, 0.039983649859, 0.008552038056, 6.856407899002, 0.006485188049, 1.000946753463, 6.744687273059, -0.000396529447, 0.0, -6.849922710953, 0.0, 0.006485188049, 6.849437019977, -0.000485690976, 0.999929095408, 6.731647477201, -0.013436325305, 0.0, -6.849922710953, 0.0, -0.000485690976), ('get', 4, 0.005571030641, 7.487840033823, 7.947034772536, 0.028914625114, 0.006184502296, 6.849043119313, -0.00087959164, 0.999871591012, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.00087959164, 6.842706863331, -0.007215847622, 0.998946579702, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.007215847622), ('group', 13, 0.018105849582, 5.787400315682, 7.005841963169, 0.072631981547, 0.015535136798, 6.852695813633, 0.00277310268, 1.000404837076, 6.746341431773, 0.001257629266, 0.0, -6.849922710953, 0.0, 0.00277310268, 6.830810825963, -0.01911188499, 0.997209912316, 6.736382627783, -0.008701174723, 0.0, -6.849922710953, 0.0, -0.01911188499), ('help', 5, 0.006963788301, 7.165911938936, 6.111528675357, 0.03458935694, 0.007398261487, 6.852004261834, 0.002081550881, 1.00030387947, 6.74428212096, -0.000801681546, 0.0, -6.849922710953, 0.0, 0.002081550881, 6.850036872863, 0.00011416191, 1.00001666616, 6.732050926176, -0.01303287633, 0.0, -6.849922710953, 0.0, 0.00011416191), ('hint', 5, 0.006963788301, 7.165911938936, 7.406786449107, 0.03458935694, 0.007398261487, 6.845219424078, -0.004703286876, 0.99931338103, 6.74428212096, -0.000801681546, 0.0, -6.849922710953, 0.0, -0.004703286876, 6.835233213784, -0.01468949717, 0.997855523662, 6.732050926176, -0.01303287633, 0.0, -6.849922710953, 0.0, -0.01468949717), ('is_file', 10, 0.013927576602, 6.165911938936, 5.988520926991, 0.059524853427, 0.012731674411, 6.850996467339, 0.001073756386, 1.000156754526, 6.745788837085, 0.000705034578, 0.0, -6.849922710953, 0.0, 0.001073756386, 6.846365178597, -0.003557532356, 0.999480646351, 6.733029712319, -0.012054090187, 0.0, -6.849922710953, 0.0, -0.003557532356), ('join', 3, 0.004178272981, 7.902877533102, 7.460172374858, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('len', 4, 0.005571030641, 7.487840033823, 7.507767147345, 0.028914625114, 0.006184502296, 6.849043119313, -0.00087959164, 0.999871591012, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.00087959164, 6.843611729571, -0.006310981382, 0.999078678454, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.006310981382), ('line', 3, 0.004178272981, 7.902877533102, 7.515406750155, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.833627436874, -0.01629527408, 0.99762110103, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.01629527408), ('lines', 6, 0.008356545961, 6.902877533102, 6.982776708683, 0.039983649859, 0.008552038056, 6.847272890277, -0.002649820676, 0.9996131605, 6.744687273059, -0.000396529447, 0.0, -6.849922710953, 0.0, -0.002649820676, 6.838288542182, -0.011634168771, 0.998301562038, 6.731647477201, -0.013436325305, 0.0, -6.849922710953, 0.0, -0.011634168771), ('link', 7, 0.009749303621, 6.680485111765, 7.306701113017, 0.045144729721, 0.009655933062, 6.847611046344, -0.002311664609, 0.999662526906, 6.745024197634, -5.9604872e-05, 0.0, -6.849922710953, 0.0, -0.002311664609, 6.839459653344, -0.010463057609, 0.9984725291, 6.731585511038, -0.013498291468, 0.0, -6.849922710953, 0.0, -0.010463057609), ('list', 12, 0.016713091922, 5.902877533102, 6.778779973355, 0.068382667174, 0.014626257835, 6.848866360533, -0.00105635042, 0.99984578652, 6.746173559913, 0.001089757407, 0.0, -6.849922710953, 0.0, -0.00105635042, 6.85213226544, 0.002209554487, 1.000322566338, 6.735083262681, -0.010000539825, 0.0, -6.849922710953, 0.0, 0.002209554487), ('m', 3, 0.004178272981, 7.902877533102, 7.440061455326, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.836488341269, -0.013434369684, 0.998038756019, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.013434369684), ('matched', 6, 0.008356545961, 6.902877533102, 6.9554963804, 0.039983649859, 0.008552038056, 6.849053719539, -0.000868991414, 0.999873138508, 6.744687273059, -0.000396529447, 0.0, -6.849922710953, 0.0, -0.000868991414, 6.840443947086, -0.009478763867, 0.998616223238, 6.731647477201, -0.013436325305, 0.0, -6.849922710953, 0.0, -0.009478763867), ('minimum', 3, 0.004178272981, 7.902877533102, 7.128322280928, 0.022887983066, 0.004895473597, 6.850409708644, 0.000486997691, 1.000071095356, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, 0.000486997691, 6.842179044924, -0.007743666029, 0.998869525051, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.007743666029), ('missing', 4, 0.005571030641, 7.487840033823, 7.459345002937, 0.028914625114, 0.006184502296, 6.849073802459, -0.000848908494, 0.999876070354, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.000848908494, 6.83823339512, -0.011689315833, 0.998293511281, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.011689315833), ('model', 3, 0.004178272981, 7.902877533102, 8.068701474103, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.837241831976, -0.012680878978, 0.998148755904, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.012680878978), ('name', 12, 0.016713091922, 5.902877533102, 7.101268158935, 0.068382667174, 0.014626257835, 6.847134488978, -0.002788221975, 0.999592955703, 6.746173559913, 0.001089757407, 0.0, -6.849922710953, 0.0, -0.002788221975, 6.820781699598, -0.029141011355, 0.995745789758, 6.735083262681, -0.010000539825, 0.0, -6.849922710953, 0.0, -0.029141011355), ('ok', 5, 0.006963788301, 7.165911938936, 7.42128553579, 0.03458935694, 0.007398261487, 6.849063811475, -0.000858899479, 0.9998746118, 6.74428212096, -0.000801681546, 0.0, -6.849922710953, 0.0, -0.000858899479, 6.837364776394, -0.01255793456, 0.998166704197, 6.732050926176, -0.01303287633, 0.0, -6.849922710953, 0.0, -0.01255793456), ('os', 3, 0.004178272981, 7.902877533102, 7.705500035729, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('p', 4, 0.005571030641, 7.487840033823, 7.241195713438, 0.028914625114, 0.006184502296, 6.850641686538, 0.000718975585, 1.000104961124, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, 0.000718975585, 6.840174803997, -0.009747906956, 0.998576931833, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.009747906956), ('parser', 7, 0.009749303621, 6.680485111765, 6.17523952622, 0.045144729721, 0.009655933062, 6.84904277587, -0.000879935083, 0.999871540874, 6.745024197634, -5.9604872e-05, 0.0, -6.849922710953, 0.0, -0.000879935083, 6.848509284434, -0.001413426519, 0.999793658034, 6.731585511038, -0.013498291468, 0.0, -6.849922710953, 0.0, -0.001413426519), ('path', 10, 0.013927576602, 6.165911938936, 5.922934945548, 0.059524853427, 0.012731674411, 6.851101440574, 0.00117872962, 1.000172079258, 6.745788837085, 0.000705034578, 0.0, -6.849922710953, 0.0, 0.00117872962, 6.847958586664, -0.001964124289, 0.999713263292, 6.733029712319, -0.012054090187, 0.0, -6.849922710953, 0.0, -0.001964124289), ('plugin', 4, 0.005571030641, 7.487840033823, 7.203782618635, 0.028914625114, 0.006184502296, 6.849073605433, -0.00084910552, 0.999876041591, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.00084910552, 6.840809942323, -0.00911276863, 0.998669653803, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.00911276863), ('print', 3, 0.004178272981, 7.902877533102, 7.549623634958, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('proc', 8, 0.011142061281, 6.487840033823, 6.975663482724, 0.050106161865, 0.01071712574, 6.85113735279, 0.001214641837, 1.000177321977, 6.745312630125, 0.000228827618, 0.0, -6.849922710953, 0.0, 0.001214641837, 6.845102263966, -0.004820446987, 0.999296277171, 6.731817504412, -0.013266298094, 0.0, -6.849922710953, 0.0, -0.004820446987), ('r', 7, 0.009749303621, 6.680485111765, 5.618797727638, 0.045144729721, 0.009655933062, 6.856738573365, 0.006815862412, 1.000995027637, 6.745024197634, -5.9604872e-05, 0.0, -6.849922710953, 0.0, 0.006815862412, 6.854475552828, 0.004552841875, 1.000664655948, 6.731585511038, -0.013498291468, 0.0, -6.849922710953, 0.0, 0.004552841875), ('readme', 3, 0.004178272981, 7.902877533102, 7.511798942274, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('rel', 9, 0.012534818942, 6.317915032381, 5.922381151467, 0.054893043072, 0.011740984002, 6.849030563428, -0.000892147525, 0.999869758016, 6.745564805114, 0.000481002608, 0.0, -6.849922710953, 0.0, -0.000892147525, 6.822027122143, -0.027895588811, 0.995927605319, 6.732308038576, -0.01277576393, 0.0, -6.849922710953, 0.0, -0.027895588811), ('returncode', 4, 0.005571030641, 7.487840033823, 7.874147168409, 0.028914625114, 0.006184502296, 6.852819450868, 0.002896739915, 1.000422886511, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, 0.002896739915, 6.846512430533, -0.00341028042, 0.999502143226, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.00341028042), ('rgb', 8, 0.011142061281, 6.487840033823, 7.022902866577, 0.050106161865, 0.01071712574, 6.850356343717, 0.000433632764, 1.000063304767, 6.745312630125, 0.000228827618, 0.0, -6.849922710953, 0.0, 0.000433632764, 6.837229963709, -0.012692747244, 0.998147023291, 6.731817504412, -0.013266298094, 0.0, -6.849922710953, 0.0, -0.012692747244), ('root', 23, 0.032033426184, 4.964278077766, 6.781815601592, 0.110226229975, 0.023576109655, 6.854424538933, 0.00450182798, 1.00065720858, 6.74752450437, 0.002440701863, 0.0, -6.849922710953, 0.0, 0.00450182798, 6.850217349929, 0.000294638976, 1.000043013475, 6.757046075386, 0.01196227288, 0.0, -6.849922710953, 0.0, 0.000294638976), ('run', 4, 0.005571030641, 7.487840033823, 7.874918849144, 0.028914625114, 0.006184502296, 6.852527930651, 0.002605219697, 1.000380328335, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, 0.002605219697, 6.84301779729, -0.006904913663, 0.998991972033, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.006904913663), ('s', 6, 0.008356545961, 6.902877533102, 6.691845139952, 0.039983649859, 0.008552038056, 6.854244958335, 0.004322247382, 1.000630992139, 6.744687273059, -0.000396529447, 0.0, -6.849922710953, 0.0, 0.004322247382, 6.843494668917, -0.006428042036, 0.999061589115, 6.731647477201, -0.013436325305, 0.0, -6.849922710953, 0.0, -0.006428042036), ('shutil', 3, 0.004178272981, 7.902877533102, 8.03448530297, 0.022887983066, 0.004895473597, 6.851837514971, 0.001914804018, 1.000279536587, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, 0.001914804018, 6.843587676441, -0.006335034512, 0.999075167009, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.006335034512), ('spec', 4, 0.005571030641, 7.487840033823, 7.425643816686, 0.028914625114, 0.006184502296, 6.849073802459, -0.000848908494, 0.999876070354, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.000848908494, 6.838602154813, -0.01132055614, 0.99834734542, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.01132055614), ('st_size', 3, 0.004178272981, 7.902877533102, 7.492872614029, 0.022887983066, 0.004895473597, 6.8518260841, 0.001903373147, 1.000277867828, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, 0.001903373147, 6.844423308304, -0.005499402649, 0.999197158438, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.005499402649), ('stat', 3, 0.004178272981, 7.902877533102, 7.499383006417, 0.022887983066, 0.004895473597, 6.851837514971, 0.001914804018, 1.000279536587, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, 0.001914804018, 6.844423308304, -0.005499402649, 0.999197158438, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.005499402649), ('status', 5, 0.006963788301, 7.165911938936, 7.349830005537, 0.03458935694, 0.007398261487, 6.845219219787, -0.004703491166, 0.999313351206, 6.74428212096, -0.000801681546, 0.0, -6.849922710953, 0.0, -0.004703491166, 6.837449825732, -0.012472885221, 0.998179120299, 6.732050926176, -0.01303287633, 0.0, -6.849922710953, 0.0, -0.012472885221), ('str', 21, 0.029247910864, 5.095522611044, 6.218804849551, 0.103302074872, 0.022095113344, 6.850197368201, 0.000274657247, 1.000040096401, 6.747337160717, 0.002253358211, 0.0, -6.849922710953, 0.0, 0.000274657247, 6.838702763763, -0.011219947191, 0.998362033024, 6.751958449588, 0.006874647082, 0.0, -6.849922710953, 0.0, -0.011219947191), ('strict', 4, 0.005571030641, 7.487840033823, 7.406809467416, 0.028914625114, 0.006184502296, 6.849056289382, -0.000866421571, 0.999873513672, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.000866421571, 6.842174451578, -0.007748259375, 0.998868854482, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.007748259375), ('subprocess', 4, 0.005571030641, 7.487840033823, 7.779430457372, 0.028914625114, 0.006184502296, 6.851272292773, 0.00134958182, 1.000197021467, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, 0.00134958182, 6.84301779729, -0.006904913663, 0.998991972033, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.006904913663), ('tail', 3, 0.004178272981, 7.902877533102, 8.295353049931, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.837733852211, -0.012188858742, 0.998220584486, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.012188858742), ('text', 5, 0.006963788301, 7.165911938936, 7.869412260966, 0.03458935694, 0.007398261487, 6.847663278828, -0.002259432126, 0.999670152172, 6.74428212096, -0.000801681546, 0.0, -6.849922710953, 0.0, -0.002259432126, 6.837680977446, -0.012241733507, 0.998212865455, 6.732050926176, -0.01303287633, 0.0, -6.849922710953, 0.0, -0.012241733507), ('tool', 4, 0.005571030641, 7.487840033823, 7.586720330101, 0.028914625114, 0.006184502296, 6.849073605433, -0.00084910552, 0.999876041591, 6.74377371374, -0.001310088766, 0.0, -6.849922710953, 0.0, -0.00084910552, 6.831627112445, -0.018295598508, 0.997329079571, 6.732862933377, -0.012220869129, 0.0, -6.849922710953, 0.0, -0.018295598508), ('tuple', 3, 0.004178272981, 7.902877533102, 7.572696106279, 0.022887983066, 0.004895473597, 6.85606237457, 0.006139663617, 1.000896311371, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, 0.006139663617, 6.844886784614, -0.005035926339, 0.999264819977, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.005035926339), ('validator', 3, 0.004178272981, 7.902877533102, 8.208957398408, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.835631711841, -0.014290999113, 0.997913699217, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.014290999113), ('visual', 3, 0.004178272981, 7.902877533102, 7.445770082568, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('visuals', 3, 0.004178272981, 7.902877533102, 7.483514509274, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858), ('w', 3, 0.004178272981, 7.902877533102, 7.105434647388, 0.022887983066, 0.004895473597, 6.850455928751, 0.000533217798, 1.000077842893, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, 0.000533217798, 6.840832900527, -0.009089810427, 0.998673005403, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.009089810427), ('which', 3, 0.004178272981, 7.902877533102, 8.035256725333, 0.022887983066, 0.004895473597, 6.8518260841, 0.001903373147, 1.000277867828, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, 0.001903373147, 6.843587676441, -0.006335034512, 0.999075167009, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.006335034512), ('world', 8, 0.011142061281, 6.487840033823, 7.25940016985, 0.050106161865, 0.01071712574, 6.850282392971, 0.000359682018, 1.000052508916, 6.745312630125, 0.000228827618, 0.0, -6.849922710953, 0.0, 0.000359682018, 6.839797414614, -0.01012529634, 0.998521837871, 6.731817504412, -0.013266298094, 0.0, -6.849922710953, 0.0, -0.01012529634), ('wrong', 3, 0.004178272981, 7.902877533102, 7.469093608793, 0.022887983066, 0.004895473597, 6.849084488917, -0.000838222036, 0.999877630439, 6.74308999687, -0.001993805636, 0.0, -6.849922710953, 0.0, -0.000838222036, 6.839457760095, -0.010464950858, 0.99847225271, 6.734185324556, -0.01089847795, 0.0, -6.849922710953, 0.0, -0.010464950858)], (83, (-0.005781961757, -0.010103801931, -0.029141011355, 0.09908725901), (0.000521395052, -0.000838222036, -0.004768855987, 0.009756950484)), ((0, 42, 32, 6, 3, 0), ([], ['Optional', 'PASS', 'WARN', 'allow_unbuilt', 'arg', 'args', 'argv', 'base', 'cand', 'candidates', 'check', 'detail', 'exc', 'expected', 'found', 'group', 'hint', 'join', 'line', 'lines', 'link', 'm', 'missing', 'model', 'name', 'ok', 'os', 'print', 'readme', 'rel', 'rgb', 'spec', 'status', 'str', 'tail', 'text', 'tool', 'validator', 'visual', 'visuals', 'world', 'wrong'], ['Path', 'action', 'add_argument', 'attrib', 'bool', 'c', 'colour', 'counts', 'diffuse', 'failed', 'g', 'get', 'is_file', 'len', 'matched', 'minimum', 'p', 'parser', 'path', 'plugin', 'proc', 'returncode', 'run', 's', 'shutil', 'st_size', 'stat', 'strict', 'subprocess', 'tuple', 'w', 'which'], ['FAIL', 'b', 'help', 'list', 'r', 'root'], ['Check', 'append', 'checks'], []), [('checks', 43, 0.084914382875, -0.001144473286), ('Check', 33, 0.09908725901, 0.002412399478), ('root', 23, 0.000294638976, 0.00450182798), ('append', 22, 0.066373799534, 0.009756950484), ('str', 21, -0.011219947191, 0.000274657247), ('FAIL', 19, 0.001772953571, 0.002062513277), ('WARN', 14, -0.013950884598, 0.002363510376), ('PASS', 13, -0.010936408436, 0.001244454231), ('group', 13, -0.01911188499, 0.00277310268), ('Path', 12, -0.007789479651, -0.000968353402)], [('Optional', 3, -0.010464950858, -0.000838222036), ('arg', 3, -0.010464751004, -0.000838354191), ('argv', 3, -0.010464950858, -0.000838222036), ('attrib', 3, -0.006365983191, 0.001901482745), ('base', 3, -0.010464950858, -0.000838222036), ('found', 3, -0.010464950858, -0.000838222036), ('join', 3, -0.010464950858, -0.000838222036), ('line', 3, -0.01629527408, -0.000838222036), ('m', 3, -0.013434369684, -0.000838222036), ('minimum', 3, -0.007743666029, 0.000486997691)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-context-tree-weighting inventory")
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
