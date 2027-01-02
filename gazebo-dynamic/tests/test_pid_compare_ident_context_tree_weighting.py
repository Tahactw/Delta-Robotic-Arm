import ast,collections,math,os,unittest
# Distinct case-sensitively; context-tree-weighting KT-estimator profile.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 3192.518211747416, 6.77817030095, 0.097631184921, 1.014614267385, 0.985596233115, 7.191654449807, 0.413484148857, 1.061002325185, 6.752970689613, -0.025199611337, 0.996282239864, 7.010302004973, 0.232131704023, 1.034246956585, 0.0, 1.0, 6.77817030095, 7.199672344489, 1.243580032457, 0.990218979207, 9.550594043118, 0.014751498701, 0.00680272109, 0.001333474505, 0.503401360544, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989), [(-575.481788252584, 0.847271287619, 575.481788252584), (-575.481788252584, 0.847271287619, 575.481788252584), (36.518211747416, 1.011571043012, -36.518211747416), (45.984288097717, 1.014614267385, -45.984288097717), (43.984288097717, 1.013969767887, -43.984288097717), (-1056.481788252584, 0.751357545716, 1056.481788252584), (237.385174738717, 1.080329775941, -237.385174738717), (-53.40718432403, 0.98354639192, 53.40718432403)], [(0, 2), (3, 6), (4, 27), (5, 86), (6, 93), (7, 193), (8, 38), (9, 26)], ([('insert', 0.990218979207), ('path', 0.999869161108), ('sys', 7.199675810614), ('dirname', 7.199677339649), ('path', 7.199446564376), ('os', 7.209407470527), ('__file__', 7.19969711113), ('KP', 7.199698726791), ('KD', 7.199699536558), ('KI_PID', 7.199699598872)], [('out_dir', 4.539158811108), ('args', 4.450032920635), ('dpi', 7.275019471667), ('print', 7.199672344836), ('dumps', 7.199672344836), ('json', 7.199672344836), ('out', 6.214269721049), ('indent', 7.228689584492), ('__name__', 7.209387499669), ('main', 7.199672344836)]), ((1, ['args']), (1, ['insert'])), ([(1, 471.0, 471, 147.0, 147, 0.0), (147, 3.197278911565, 18, 2.414965986395, 14, 0.360544217687), (354, 1.324858757062, 8, 1.177966101695, 7, 0.802259887006)], 502, [(('axes', 'col'), 8, 7, 1.0), (('float', 'x'), 7, 4, 1.0), (('_', '_'), 6, 4, 1.0), (('x', 'r'), 6, 5, 1.0), (('x', 'x'), 5, 2, 1.0), (('_', 'rows'), 4, 4, 1.0), (('e', '_'), 4, 2, 1.0), (('os', 'out_dir'), 4, 1, 1.0), (('out_dir', 'args'), 4, 4, 1.0), (('path', 'os'), 4, 2, 1.0)]), [(('r',), 18, 10, 0.704747999695), (('rows',), 18, 14, 0.610956155102), (('x',), 18, 7, 0.998355492897), (('_',), 15, 6, 0.999651462071), (('p',), 12, 8, 0.799519259034), (('axes',), 9, 2, 0.999993072118), (('col',), 9, 7, 0.730132450331), (('path',), 9, 6, 0.821691786134), (('t',), 9, 6, 0.967346481347), (('ki',), 8, 6, 0.867896162678)], [(1, 0.990218979207, 0.990218979207, 0.0, 0.0), (2, 1.990088140315, 0.995044070158, 0.999869161108, 2.009745502867), (4, 16.389441290578, 4.097360322645, 14.399353150263, 8.23553538085), (8, 45.197691163403, 5.649711395425, 28.808249872825, 2.757732271776), (16, 102.795260109516, 6.424703756845, 57.597568946113, 2.274347593064), (32, 218.06530215141, 6.814540692232, 115.270042041893, 2.121355614248), (64, 427.092571686326, 6.673321432599, 209.027269534917, 1.958553550119), (128, 880.972085438399, 6.882594417487, 453.879513752073, 2.062719288139), (256, 1740.163100864188, 6.797512112751, 859.191015425789, 1.975276095154), (471, 3192.518211747416, 6.77817030095, 1452.355110883228, 1.834608612355)], [(7.191654449807, 0.511115333778, 0.413484148857, 1.061002325185), (6.739807903319, 0.059268787289, -0.038362397631, 0.994340301891), (6.77629516206, 0.095756046031, -0.00187513889, 0.999723356185), (6.767985871594, 0.087446755564, -0.010184429356, 0.998497466292), (6.44849777182, -0.232041344209, -0.32967252913, 0.951362607534), (6.632809169339, -0.04772994669, -0.145361131611, 0.978554517642), (6.907965368582, 0.227426252553, 0.129795067632, 1.019148982966), (7.009574714422, 0.329035598392, 0.231404413472, 1.034139657636), (6.289918086938, -0.390621029091, -0.488252214012, 0.927966959764), (6.818883357902, 0.138344241873, 0.040713056952, 1.006006496613), (6.753038713343, 0.072499597314, -0.025131587607, 0.996292275571), (6.766800492582, 0.086261376552, -0.011369808368, 0.998322584435), (6.09831142823, -0.582227687799, -0.67985887272, 0.899698761976), (6.090663460077, -0.589875655952, -0.687506840873, 0.898570438577), (5.317158419675, -1.363380696354, -1.461011881275, 0.784453352984), (5.182142130877, -1.498396985152, -1.596028170072, 0.764534070522), (6.584667829799, -0.09587128623, -0.193502471151, 0.971452108377), (6.797186502795, 0.116647386766, 0.019016201845, 1.002805506649)], 0.589523980963135, [], [(6.709745762712, -0.068424538238, 0.989905160951, 6.688257907587, 0.007718791557, -0.076143329796, 9), (6.693617021277, -0.084553279673, 0.98752564838, 6.672793995676, -0.007745120353, -0.07680815932, 9)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.211022234441, 1.031587605547, 0.11339104952, 1.016728858156, 3.370506315031), (-4.72300196104, 0.293020835743, -4.820633145961, 0.288800231932, -75.437112007429), (-0.406371309217, 0.939170880949, -0.504002494137, 0.925643282514, -6.490676527949), (-5.850030641453, 0.124317582781, -5.947661826374, 0.122526941299, -93.438330194769), (2.340692306476, 1.350374762549, 2.243061121555, 1.330924279262, 37.386194025569), (-1.401805974009, 0.790165741168, -1.49943715893, 0.778784378032, -22.390038188911), (0.020097826646, 1.003008413887, -0.077533358275, 0.988561314509, 0.321008124136), (-6.660441289383, 0.003008413887, -6.758072474304, 0.002965081394, -106.382436363733), (0.359800586731, 1.053858016618, 0.26216940181, 1.038678491417, 5.746835886469), (1.319460883971, 1.197508144336, 1.22182969905, 1.180259516182, 21.074799315058), (0.0, 1.0, -0.097631184921, 0.985596233115, 0.0), (0.004246284501, 1.000635620034, -0.09338490042, 0.986222697826, 0.067822847029), (0.511115333778, 1.076508096862, 0.413484148857, 1.061002325185, 8.163677466366), (-0.68696923549, 0.897168593199, -0.784600420411, 0.884245985926, -10.972465307198), (0.293366919456, 1.043913659416, 0.195735734536, 1.028877370418, 4.685738719751), (-0.194147930854, 0.97093828395, -0.291779115774, 0.956953115248, -3.100985205304), (0.184701840492, 1.027647744783, 0.087070655571, 1.012845746227, 2.950109600651), (0.094970887194, 1.014216051361, -0.002660297727, 0.999607519787, 1.516901647258), (0.0, 1.0, -0.097631184921, 0.985596233115, 0.0), (0.167156380737, 1.025021390914, 0.069525195816, 1.010257221747, 2.669868596382), (-0.528159700629, 0.920940557123, -0.62579088555, 0.907675544024, -8.435914874227), (0.369726898004, 1.055343871442, 0.272095713083, 1.040142944335, 5.905381714205), (-0.201175666464, 0.969886312621, -0.298806851384, 0.955916296269, -3.213234169575), (0.047923549253, 1.007173605067, -0.049707635668, 0.992666511247, 0.765448370049), (-0.054750609422, 0.991804462414, -0.152381794343, 0.977518742142, -0.874492089886), (-0.187221477956, 0.971975094419, -0.284852662877, 0.957974991741, -2.990353956927), (0.234595678216, 1.035116279411, 0.136964493295, 1.020206705824, 3.747027970772), (0.223602416104, 1.033470714297, 0.125971231183, 1.018584843046, 3.57144050498), (0.202547144894, 1.030318981953, 0.104915959973, 1.01547850752, 3.235139807732), (0.309166334236, 1.0462786504, 0.211535149315, 1.031208296623, 4.938091403963), (0.258236513792, 1.038655041054, 0.160605328872, 1.023694495969, 4.124626027272), (0.325021341142, 1.048651962888, 0.227390156221, 1.033547424471, 5.191332021197), (-6.61793064872, 0.009371768688, -6.71556183364, 0.009236779917, -105.703444487869), (0.32299278514, 1.048348311346, 0.225361600219, 1.033248146655, 5.158931355778), (-6.660801648883, 0.002954472207, -6.758432833804, 0.002911916678, -106.388192126743), (-5.257581542286, 0.21300041045, -5.355212727207, 0.209932402192, -83.975567015498), (-0.488853417947, 0.926824256328, -0.586484602867, 0.913474495796, -7.808103902784), (-6.625404273702, 0.00825305284, -6.723035458623, 0.008134177791, -105.822815322258)], [(86.674731810364, 1.844986645807, 79.492911951135, 1.724262217268), (84.606549992182, 1.824824068076, 77.424730132953, 1.705418952974), (105.071742243639, 2.024337972477, 97.88992238441, 1.891877910799), (161.065836104842, 2.570220960155, 153.884016245614, 2.402041717589), (116.089876458517, 2.131753087342, 108.908056599288, 1.992264449935), (74.424731810364, 1.725562146938, 67.242911951135, 1.612652113376), (74.424731810364, 1.725562146938, 67.242911951135, 1.612652113376), (96.314328413336, 1.938962482021, 89.132508554107, 1.812088860397), (116.297198720966, 2.133774259366, 109.115378861737, 1.994153369058), (69.24632439307, 1.675078170549, 62.064504533841, 1.565471493797), (62.66816856454, 1.610948132728, 55.486348705312, 1.505537726006), (-78.854168893791, 0.231255542535, -86.03598875302, 0.216123620966), (-95.80186572915, 0.066033485264, -102.983685588379, 0.061712665495), (-102.263166278808, 0.003042662392, -109.444986138037, 0.002843569526)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.124204475965, 8.879583249613), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.151212611427, 7.879583249613), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.154357713772, 7.294620748892), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.107323787552, 6.879583249613), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.039700910522, 6.557655154725), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.099471834545, 6.294620748892), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.044175640694, 6.072228327555), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.064109324871, 5.879583249613), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.067855291553, 5.70965824817), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.147588409099, 4.879257629481)], [('DT', 6, 0.012738853503, 6.294620748892, 6.060644689562, 0.055580874201, 0.012002961166, 6.779254660238, 0.001084359289, 1.000159978171, 6.68109215425, 0.000553038221, 0.0, -6.77817030095, 0.0, 0.001084359289, 6.764991156664, -0.013179144286, 0.998055648693, 6.667022364246, -0.013516751783, 0.0, -6.77817030095, 0.0, -0.013179144286), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, 6.80959206054, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.765863746676, -0.012306554274, 0.998184384026, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.012306554274), ('KD', 3, 0.006369426752, 7.294620748892, 6.322608322072, 0.032205387295, 0.006954910634, 6.784774016288, 0.006603715338, 1.000974262234, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.006603715338, 6.773436839153, -0.004733461797, 0.999301660834, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.004733461797), ('KI_PID', 3, 0.006369426752, 7.294620748892, 6.703727431791, 0.032205387295, 0.006954910634, 6.780584009923, 0.002413708973, 1.000356100373, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.002413708973, 6.76614986727, -0.01202043368, 0.998226596095, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.01202043368), ('KP', 3, 0.006369426752, 7.294620748892, 6.97277096636, 0.032205387295, 0.006954910634, 6.782667656688, 0.004497355738, 1.000663505863, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.004497355738, 6.773436839153, -0.004733461797, 0.999301660834, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.004733461797), ('Q_START', 4, 0.008492569002, 6.879583249613, 6.736512043724, 0.040497356543, 0.00874560188, 6.781368286206, 0.003197985256, 1.000471806566, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, 0.003197985256, 6.769075912924, -0.009094388026, 0.998658282749, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.009094388026), ('Q_STEP', 5, 0.010615711253, 6.557655154725, 6.314114531861, 0.04825286817, 0.010420442483, 6.781339890651, 0.003169589701, 1.000467617301, 6.680474081792, -6.5034237e-05, 0.0, -6.77817030095, 0.0, 0.003169589701, 6.772216884109, -0.005953416841, 0.99912167789, 6.666460508509, -0.01407860752, 0.0, -6.77817030095, 0.0, -0.005953416841), ('T_END', 3, 0.006369426752, 7.294620748892, 6.802117104971, 0.032205387295, 0.006954910634, 6.779306642328, 0.001136341378, 1.000167647216, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.001136341378, 6.767946031689, -0.010224269261, 0.998491588614, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.010224269261), ('_', 15, 0.031847133758, 4.972692654004, 5.408532288364, 0.109770952004, 0.023705573059, 6.776738470407, -0.001431830543, 0.999788758547, 6.684071421262, 0.003532305233, 0.0, -6.77817030095, 0.0, -0.001431830543, 6.796250013704, 0.018079712754, 1.002667344128, 6.690025040516, 0.009485924487, 0.0, -6.77817030095, 0.0, 0.018079712754), ('abs', 3, 0.006369426752, 7.294620748892, 7.710204965914, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.765863746676, -0.012306554274, 0.998184384026, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.012306554274), ('ap', 4, 0.008492569002, 6.879583249613, 7.857398452532, 0.040497356543, 0.00874560188, 6.777213526594, -0.000956774356, 0.999858844745, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, -0.000956774356, 6.767004596314, -0.011165704636, 0.998352696356, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.011165704636), ('args', 6, 0.012738853503, 6.294620748892, 6.585998961118, 0.055580874201, 0.012002961166, 6.777176814385, -0.000993486565, 0.999853428503, 6.68109215425, 0.000553038221, 0.0, -6.77817030095, 0.0, -0.000993486565, 6.777199142216, -0.000971158734, 0.999856722583, 6.667022364246, -0.013516751783, 0.0, -6.77817030095, 0.0, -0.000971158734), ('ax', 3, 0.006369426752, 7.294620748892, 7.235803542887, 0.032205387295, 0.006954910634, 6.773860536032, -0.004309764918, 0.999364169868, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.004309764918, 6.762477032697, -0.015693268253, 0.99768473385, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.015693268253), ('axes', 9, 0.019108280255, 5.70965824817, 6.994743266996, 0.075623570382, 0.016331279268, 6.776956350158, -0.001213950792, 0.999820902878, 6.682430857406, 0.001891741376, 0.0, -6.77817030095, 0.0, -0.001213950792, 6.801792845692, 0.023622544742, 1.003485091654, 6.671618171492, -0.008920944537, 0.0, -6.77817030095, 0.0, 0.023622544742), ('bench', 4, 0.008492569002, 6.879583249613, 7.29348806294, 0.040497356543, 0.00874560188, 6.777213941148, -0.000956359802, 0.999858905905, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, -0.000956359802, 6.762912106105, -0.015258194844, 0.997748921292, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.015258194844), ('c', 3, 0.006369426752, 7.294620748892, 7.206171070045, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.765863746676, -0.012306554274, 0.998184384026, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.012306554274), ('col', 9, 0.019108280255, 5.70965824817, 5.058551571418, 0.075623570382, 0.016331279268, 6.779143826059, 0.000973525109, 1.000143626534, 6.682430857406, 0.001891741376, 0.0, -6.77817030095, 0.0, 0.000973525109, 6.803569856186, 0.025399555236, 1.003747258347, 6.671618171492, -0.008920944537, 0.0, -6.77817030095, 0.0, 0.025399555236), ('ctl', 5, 0.010615711253, 6.557655154725, 6.578977666553, 0.04825286817, 0.010420442483, 6.777195949259, -0.000974351691, 0.999856251518, 6.680474081792, -6.5034237e-05, 0.0, -6.77817030095, 0.0, -0.000974351691, 6.766018557143, -0.012151743807, 0.998207223592, 6.666460508509, -0.01407860752, 0.0, -6.77817030095, 0.0, -0.012151743807), ('default', 3, 0.006369426752, 7.294620748892, 7.984391971783, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.765863746676, -0.012306554274, 0.998184384026, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.012306554274), ('e', 7, 0.014861995754, 6.072228327555, 6.425461362339, 0.062553366486, 0.013508704919, 6.782034913819, 0.003864612869, 1.000570155764, 6.681606143442, 0.001067027413, 0.0, -6.77817030095, 0.0, 0.003864612869, 6.759073078021, -0.019097222929, 0.997182540113, 6.668113963956, -0.012425152073, 0.0, -6.77817030095, 0.0, -0.019097222929), ('err', 3, 0.006369426752, 7.294620748892, 7.141669462665, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.763144322109, -0.015025978841, 0.997783180685, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.015025978841), ('f', 6, 0.012738853503, 6.294620748892, 7.435979076931, 0.055580874201, 0.012002961166, 6.777180178139, -0.000990122811, 0.999853924766, 6.68109215425, 0.000553038221, 0.0, -6.77817030095, 0.0, -0.000990122811, 6.761624916753, -0.016545384197, 0.997559019107, 6.667022364246, -0.013516751783, 0.0, -6.77817030095, 0.0, -0.016545384197), ('fig', 4, 0.008492569002, 6.879583249613, 7.199672344836, 0.040497356543, 0.00874560188, 6.777213941148, -0.000956359802, 0.999858905905, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, -0.000956359802, 6.764895588554, -0.013274712396, 0.998041549296, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.013274712396), ('float', 7, 0.014861995754, 6.072228327555, 6.956477682536, 0.062553366486, 0.013508704919, 6.78490918366, 0.00673888271, 1.000994203806, 6.681606143442, 0.001067027413, 0.0, -6.77817030095, 0.0, 0.00673888271, 6.783970470121, 0.005800169171, 1.000855713107, 6.668113963956, -0.012425152073, 0.0, -6.77817030095, 0.0, 0.005800169171), ('gazebo', 3, 0.006369426752, 7.294620748892, 7.245138921783, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.765863746676, -0.012306554274, 0.998184384026, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.012306554274), ('inertia', 4, 0.008492569002, 6.879583249613, 6.278468966228, 0.040497356543, 0.00874560188, 6.779529767764, 0.001359466815, 1.000200565456, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, 0.001359466815, 6.759727605001, -0.018442695949, 0.997279104075, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.018442695949), ('join', 3, 0.006369426752, 7.294620748892, 6.890151239736, 0.032205387295, 0.006954910634, 6.782282114959, 0.004111814009, 1.000606625952, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.004111814009, 6.76881377998, -0.00935652097, 0.998619609636, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.00935652097), ('k', 4, 0.008492569002, 6.879583249613, 6.95352843367, 0.040497356543, 0.00874560188, 6.777213526594, -0.000956774356, 0.999858844745, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, -0.000956774356, 6.76826771835, -0.0099025826, 0.998539047831, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.0099025826), ('key', 3, 0.006369426752, 7.294620748892, 7.206347534043, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.763800706472, -0.014369594478, 0.997880018672, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.014369594478), ('ki', 8, 0.016985138004, 5.879583249613, 6.380429432225, 0.069221512566, 0.014948723624, 6.783917070786, 0.005746769836, 1.000847834973, 6.682046156411, 0.001507040382, 0.0, -6.77817030095, 0.0, 0.005746769836, 6.771721985164, -0.006448315786, 0.999048664241, 6.669663659895, -0.010875456134, 0.0, -6.77817030095, 0.0, -0.006448315786), ('label', 4, 0.008492569002, 6.879583249613, 6.912003967148, 0.040497356543, 0.00874560188, 6.777213526594, -0.000956774356, 0.999858844745, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, -0.000956774356, 6.76826771835, -0.0099025826, 0.998539047831, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.0099025826), ('len', 8, 0.016985138004, 5.879583249613, 6.615702228133, 0.069221512566, 0.014948723624, 6.777053433553, -0.001116867397, 0.999835225828, 6.682046156411, 0.001507040382, 0.0, -6.77817030095, 0.0, -0.001116867397, 6.760859921267, -0.017310379683, 0.997446157456, 6.669663659895, -0.010875456134, 0.0, -6.77817030095, 0.0, -0.017310379683), ('math', 6, 0.012738853503, 6.294620748892, 6.578222668113, 0.055580874201, 0.012002961166, 6.782634109578, 0.004463808628, 1.000658556576, 6.68109215425, 0.000553038221, 0.0, -6.77817030095, 0.0, 0.004463808628, 6.774614456929, -0.003555844021, 0.999475397657, 6.667022364246, -0.013516751783, 0.0, -6.77817030095, 0.0, -0.003555844021), ('max', 8, 0.016985138004, 5.879583249613, 6.368397450629, 0.069221512566, 0.014948723624, 6.777155306176, -0.001014994774, 0.999850255345, 6.682046156411, 0.001507040382, 0.0, -6.77817030095, 0.0, -0.001014994774, 6.760435646535, -0.017734654415, 0.99738356317, 6.669663659895, -0.010875456134, 0.0, -6.77817030095, 0.0, -0.017734654415), ('name', 6, 0.012738853503, 6.294620748892, 6.786631814719, 0.055580874201, 0.012002961166, 6.779212692478, 0.001042391528, 1.000153786565, 6.68109215425, 0.000553038221, 0.0, -6.77817030095, 0.0, 0.001042391528, 6.770367151599, -0.00780314935, 0.99884878234, 6.667022364246, -0.013516751783, 0.0, -6.77817030095, 0.0, -0.00780314935), ('open', 3, 0.006369426752, 7.294620748892, 7.855218331528, 0.032205387295, 0.006954910634, 6.777212100334, -0.000958200616, 0.999858634326, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000958200616, 6.76833817927, -0.00983212168, 0.998549443103, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.00983212168), ('os', 5, 0.010615711253, 6.557655154725, 6.258717853606, 0.04825286817, 0.010420442483, 6.78085607572, 0.00268577477, 1.000396238904, 6.680474081792, -6.5034237e-05, 0.0, -6.77817030095, 0.0, 0.00268577477, 6.781872864161, 0.003702563212, 1.000546248183, 6.666460508509, -0.01407860752, 0.0, -6.77817030095, 0.0, 0.003702563212), ('out', 3, 0.006369426752, 7.294620748892, 6.889278138102, 0.032205387295, 0.006954910634, 6.777232559965, -0.000937740985, 0.999861652785, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937740985, 6.767968669977, -0.010201630973, 0.998494928495, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.010201630973), ('out_dir', 4, 0.008492569002, 6.879583249613, 6.284657873837, 0.040497356543, 0.00874560188, 6.787251851343, 0.009081550393, 1.001339823284, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, 0.009081550393, 6.779145486589, 0.000975185639, 1.000143871516, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, 0.000975185639), ('p', 12, 0.025477707006, 5.294620748892, 5.960826328271, 0.093501947624, 0.020192202127, 6.776926561542, -0.001243739408, 0.999816508091, 6.683359532279, 0.00282041625, 0.0, -6.77817030095, 0.0, -0.001243739408, 6.771945612266, -0.006224688684, 0.999081656493, 6.679539369755, -0.000999746274, 0.0, -6.77817030095, 0.0, -0.006224688684), ('path', 9, 0.019108280255, 5.70965824817, 5.917684359319, 0.075623570382, 0.016331279268, 6.777010549292, -0.001159751658, 0.999828899009, 6.682430857406, 0.001891741376, 0.0, -6.77817030095, 0.0, -0.001159751658, 6.774057521773, -0.004112779177, 0.999393231655, 6.671618171492, -0.008920944537, 0.0, -6.77817030095, 0.0, -0.004112779177), ('payload', 6, 0.012738853503, 6.294620748892, 6.907132586705, 0.055580874201, 0.012002961166, 6.777179499322, -0.000990801628, 0.999853824619, 6.68109215425, 0.000553038221, 0.0, -6.77817030095, 0.0, -0.000990801628, 6.763670801415, -0.014499499535, 0.997860853462, 6.667022364246, -0.013516751783, 0.0, -6.77817030095, 0.0, -0.014499499535), ('payload_kg', 5, 0.010615711253, 6.557655154725, 6.197365920806, 0.04825286817, 0.010420442483, 6.779270570997, 0.001100270047, 1.000162325524, 6.680474081792, -6.5034237e-05, 0.0, -6.77817030095, 0.0, 0.001100270047, 6.768649456715, -0.009520844235, 0.998595366624, 6.666460508509, -0.01407860752, 0.0, -6.77817030095, 0.0, -0.009520844235), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, 6.464526404613, 0.032205387295, 0.006954910634, 6.779307460084, 0.001137159134, 1.000167767861, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.001137159134, 6.767946863965, -0.010223436985, 0.998491711401, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.010223436985), ('q', 6, 0.012738853503, 6.294620748892, 6.265492080466, 0.055580874201, 0.012002961166, 6.779139650553, 0.000969349603, 1.000143010512, 6.68109215425, 0.000553038221, 0.0, -6.77817030095, 0.0, 0.000969349603, 6.768260187707, -0.009910113243, 0.998537936817, 6.667022364246, -0.013516751783, 0.0, -6.77817030095, 0.0, -0.009910113243), ('qd', 6, 0.012738853503, 6.294620748892, 6.307505345979, 0.055580874201, 0.012002961166, 6.77914032867, 0.00097002772, 1.000143110556, 6.68109215425, 0.000553038221, 0.0, -6.77817030095, 0.0, 0.00097002772, 6.762756021564, -0.015414279386, 0.997725893759, 6.667022364246, -0.013516751783, 0.0, -6.77817030095, 0.0, -0.015414279386), ('qdes', 3, 0.006369426752, 7.294620748892, 7.170976812266, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.765863746676, -0.012306554274, 0.998184384026, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.012306554274), ('qq', 4, 0.008492569002, 6.879583249613, 7.141985514263, 0.040497356543, 0.00874560188, 6.783795969905, 0.005625668955, 1.000829968665, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, 0.005625668955, 6.76243348416, -0.015736816789, 0.997678309029, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.015736816789), ('r', 18, 0.03821656051, 4.70965824817, 6.352570764036, 0.124757439597, 0.026941978229, 6.774692763251, -0.003477537699, 0.99948695038, 6.684648850409, 0.00410973438, 0.0, -6.77817030095, 0.0, -0.003477537699, 6.799344975807, 0.021174674858, 1.003123951438, 6.70263625353, 0.022097137501, 0.0, -6.77817030095, 0.0, 0.021174674858), ('rows', 18, 0.03821656051, 4.70965824817, 5.728408734865, 0.124757439597, 0.026941978229, 6.776867764294, -0.001302536655, 0.99980783359, 6.684648850409, 0.00410973438, 0.0, -6.77817030095, 0.0, -0.001302536655, 6.778274619239, 0.000104318289, 1.000015390332, 6.70263625353, 0.022097137501, 0.0, -6.77817030095, 0.0, 0.000104318289), ('run_step', 3, 0.006369426752, 7.294620748892, 7.462799737567, 0.032205387295, 0.006954910634, 6.781432852044, 0.003262551094, 1.000481332122, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.003262551094, 6.772201842646, -0.005968458303, 0.999119458786, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.005968458303), ('series', 3, 0.006369426752, 7.294620748892, 7.289850012942, 0.032205387295, 0.006954910634, 6.779317549329, 0.001147248379, 1.000169256352, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.001147248379, 6.767957062968, -0.010213237982, 0.998493216085, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.010213237982), ('sqrt', 3, 0.006369426752, 7.294620748892, 7.812871421411, 0.032205387295, 0.006954910634, 6.783148342183, 0.004978041233, 1.000734422567, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, 0.004978041233, 6.774350852122, -0.003819448828, 0.999436507397, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.003819448828), ('ss', 3, 0.006369426752, 7.294620748892, 7.581549308553, 0.032205387295, 0.006954910634, 6.777232838346, -0.000937462604, 0.999861693855, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937462604, 6.765863746676, -0.012306554274, 0.998184384026, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.012306554274), ('stats', 4, 0.008492569002, 6.879583249613, 7.725556666205, 0.040497356543, 0.00874560188, 6.777171967984, -0.000998332966, 0.999852713502, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, -0.000998332966, 6.756944996621, -0.021225304329, 0.996868579073, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.021225304329), ('sum', 7, 0.014861995754, 6.072228327555, 6.765423445435, 0.062553366486, 0.013508704919, 6.777164130729, -0.001006170221, 0.999851557253, 6.681606143442, 0.001067027413, 0.0, -6.77817030095, 0.0, -0.001006170221, 6.770890405389, -0.007279895561, 0.998925979248, 6.668113963956, -0.012425152073, 0.0, -6.77817030095, 0.0, -0.007279895561), ('t', 9, 0.019108280255, 5.70965824817, 6.098937918364, 0.075623570382, 0.016331279268, 6.776966202602, -0.001204098348, 0.999822356433, 6.682430857406, 0.001891741376, 0.0, -6.77817030095, 0.0, -0.001204098348, 6.769114030665, -0.009056270285, 0.998663906352, 6.671618171492, -0.008920944537, 0.0, -6.77817030095, 0.0, -0.009056270285), ('tau', 8, 0.016985138004, 5.879583249613, 6.219244288383, 0.069221512566, 0.014948723624, 6.777081483476, -0.001088817474, 0.999839364102, 6.682046156411, 0.001507040382, 0.0, -6.77817030095, 0.0, -0.001088817474, 6.753609870161, -0.024560430789, 0.99637653973, 6.669663659895, -0.010875456134, 0.0, -6.77817030095, 0.0, -0.024560430789), ('taus', 4, 0.008492569002, 6.879583249613, 7.656030406068, 0.040497356543, 0.00874560188, 6.777213941148, -0.000956359802, 0.999858905905, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, -0.000956359802, 6.764895588554, -0.013274712396, 0.998041549296, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.013274712396), ('tip', 3, 0.006369426752, 7.294620748892, 6.622239340686, 0.032205387295, 0.006954910634, 6.777232559965, -0.000937740985, 0.999861652785, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937740985, 6.769229093035, -0.008941207915, 0.998680881784, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.008941207915), ('track', 4, 0.008492569002, 6.879583249613, 7.6189838466, 0.040497356543, 0.00874560188, 6.777182800368, -0.000987500582, 0.99985431163, 6.679698490352, -0.000840625677, 0.0, -6.77817030095, 0.0, -0.000987500582, 6.765118501917, -0.013051799033, 0.998074436249, 6.66652973132, -0.014009384709, 0.0, -6.77817030095, 0.0, -0.013051799033), ('w', 3, 0.006369426752, 7.294620748892, 6.883266678514, 0.032205387295, 0.006954910634, 6.777232559965, -0.000937740985, 0.999861652785, 6.678655458446, -0.001883657583, 0.0, -6.77817030095, 0.0, -0.000937740985, 6.769229093035, -0.008941207915, 0.998680881784, 6.667384165276, -0.013154950753, 0.0, -6.77817030095, 0.0, -0.008941207915), ('x', 18, 0.03821656051, 4.70965824817, 5.61461959145, 0.124757439597, 0.026941978229, 6.783345670303, 0.005175369353, 1.000763534866, 6.684648850409, 0.00410973438, 0.0, -6.77817030095, 0.0, 0.005175369353, 6.821119782414, 0.042949481464, 1.006336441777, 6.70263625353, 0.022097137501, 0.0, -6.77817030095, 0.0, 0.042949481464)], (63, (-0.007464986075, -0.010201630973, -0.024560430789, 0.042949481464), (0.000683884004, -0.000937462604, -0.004309764918, 0.009081550393)), ((0, 32, 22, 4, 5, 0), ([], ['DT', 'INTEGRAL_CLAMP', 'KI_PID', 'T_END', 'abs', 'ap', 'ax', 'bench', 'c', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'gazebo', 'inertia', 'key', 'len', 'max', 'out', 'payload', 'plant_coeffs', 'qd', 'qdes', 'qq', 'series', 'ss', 'stats', 'tau', 'taus', 'track'], ['KD', 'KP', 'Q_START', 'Q_STEP', 'args', 'join', 'k', 'ki', 'label', 'math', 'name', 'open', 'p', 'path', 'payload_kg', 'q', 'run_step', 'sqrt', 'sum', 't', 'tip', 'w'], ['float', 'os', 'out_dir', 'rows'], ['_', 'axes', 'col', 'r', 'x'], []), [('r', 18, 0.021174674858, -0.003477537699), ('rows', 18, 0.000104318289, -0.001302536655), ('x', 18, 0.042949481464, 0.005175369353), ('_', 15, 0.018079712754, -0.001431830543), ('p', 12, -0.006224688684, -0.001243739408), ('axes', 9, 0.023622544742, -0.001213950792), ('col', 9, 0.025399555236, 0.000973525109), ('path', 9, -0.004112779177, -0.001159751658), ('t', 9, -0.009056270285, -0.001204098348), ('ki', 8, -0.006448315786, 0.005746769836)], [('INTEGRAL_CLAMP', 3, -0.012306554274, -0.000937462604), ('KD', 3, -0.004733461797, 0.006603715338), ('KI_PID', 3, -0.01202043368, 0.002413708973), ('KP', 3, -0.004733461797, 0.004497355738), ('T_END', 3, -0.010224269261, 0.001136341378), ('abs', 3, -0.012306554274, -0.000937462604), ('ax', 3, -0.015693268253, -0.004309764918), ('c', 3, -0.012306554274, -0.000937462604), ('default', 3, -0.012306554274, -0.000937462604), ('err', 3, -0.015025978841, -0.000937462604)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-context-tree-weighting inventory")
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
