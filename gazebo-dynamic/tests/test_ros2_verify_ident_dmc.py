import ast,collections,math,os,unittest
# Distinct case-sensitively; dynamic Markov compression profile.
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
 def repair(seq,tie="min",select="overlap",threshold=2,cap=None):
  S=[("T",t) for t in seq]; rules=[]; rounds=[]
  yields={}; depths={}
  def yld(sym):
   return 1 if sym[0]=="T" else yields[sym[1]]
  def dep(sym):
   return 0 if sym[0]=="T" else depths[sym[1]]
  while len(S)>1 and (cap is None or len(rules)<cap):
   pairs=list(zip(S,S[1:]))
   if select=="overlap":
    cnt=collections.Counter(pairs)
   else:
    pos={}
    for i,pr in enumerate(pairs): pos.setdefault(pr,[]).append(i)
    cnt=collections.Counter()
    for pr,ps_ in pos.items():
     c=0; last=-2
     for i in ps_:
      if i>=last+2: c+=1; last=i
     cnt[pr]=c
   mx=max(cnt.values())
   if mx<threshold: break
   cands=[pr for pr,c in cnt.items() if c==mx]
   if tie=="min": pair=min(cands,key=repr)
   elif tie=="max": pair=max(cands,key=repr)
   else:
    first={}
    for i,pr in enumerate(pairs):
     if pr not in first: first[pr]=i
    pair=min(cands,key=lambda pr:(first[pr],repr(pr)))
   k=len(rules)+1; nt=("R",k); before=len(S)
   out=[]; i=0; reps=0; nS=len(S); pa,pb=pair
   while i<nS:
    if i<nS-1 and S[i]==pa and S[i+1]==pb:
     out.append(nt); i+=2; reps+=1
    else:
     out.append(S[i]); i+=1
   S=out; rules.append(pair)
   yields[k]=yld(pair[0])+yld(pair[1])
   depths[k]=1+max(dep(pair[0]),dep(pair[1]))
   rounds.append((k,repr(pair),mx,reps,before,len(S),yields[k]))
  return rules,S,rounds,yields,depths
 def rep_stats(seq,**kw):
  rules,S,rounds,yields,depths=repair(seq,**kw)
  n=len(seq); Vseq=len(set(seq)); R=len(rules); M=len(S); G=M+2*R
  A=Vseq+R
  B=G*math.ceil(math.log2(A)) if A>1 else 0
  return R,M,G,B
 rules0,S0,rounds0,yields0,depths0=repair(x)
 Rcnt=len(rules0); M0=len(S0); G0=M0+2*Rcnt; A0=V+Rcnt
 Brep0=G0*math.ceil(math.log2(A0)) if A0>1 else 0
 def dmc(seq,alpha0=0.5,T=4,beta=0.5,guard=True,reset_tc=True):
  seq=list(seq); Vseq=len(set(seq))
  # state: [b,e,C,next,default,tc,visits]
  states=[[alpha0,{},Vseq*alpha0,{},0,{},0]]
  cur=0; clones=0; bits=[]; recs=[]
  for tok in seq:
   st_id=[cur]
   st=states[cur]
   dest=st[3].get(tok,st[4])
   dest_visits_before=states[dest][6]
   if st[2]<=0:
    p=1/Vseq if Vseq else 1.0
    bits.append(-math.log2(p) if p>0 else 0.0)
    st[6]+=1; st[1][tok]=1.0; st[2]=1.0
   else:
    c=st[1].get(tok,st[0]); p=c/st[2]
    bits.append(-math.log2(p) if p>0 else 0.0)
    st[6]+=1; st[1][tok]=c+1; st[2]+=1
   st[5][tok]=st[5].get(tok,0)+1
   cloned=False
   if st[5][tok]>=T and (not guard or dest_visits_before>st[5][tok]):
    ds=states[dest]; nid=len(states)
    states.append([beta*ds[0],
     {a:beta*v for a,v in ds[1].items()} if beta else {},
     beta*ds[2],dict(ds[3]),
     nid if ds[4]==dest else ds[4],{},0])
    st[3][tok]=nid
    if reset_tc: st[5][tok]=0
    cur=nid; clones+=1; cloned=True
   else:
    cur=dest
   recs.append((tok,st_id[0],r12(p),r12(bits[-1]),cloned))
  return sum(bits),bits,states,clones,cur,recs
 Bdmc0,dbits0,states0,clones0,cur0,recs0=dmc(x)
 base=Bdmc0/N if N else 0.0
 G0N=G0/N if N else 0.0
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
 S=len(states0)
 visits=[st[6] for st in states0]
 def stats(vals):
  if not vals: return (0.0,0.0,0.0,0,0)
  muv=sum(vals)/len(vals)
  return tuple(r12(v) for v in (muv,med7(sorted(vals)),
   math.sqrt(sum((v-muv)**2 for v in vals)/len(vals)),min(vals),max(vals)))
 bands=[(0,1),(1,2),(2,4),(4,6),(6,8),(8,10),(10,None)]
 band_rows=[]
 for lo,hi in bands:
  c=sum(1 for b in dbits0 if b>=lo and (hi is None or b<hi))
  band_rows.append((lo,hi,c,r12(c/N) if N else 0.0))
 deciles=[r12(med7(sorted(dbits0),q/10)) if dbits0 else 0.0 for q in range(1,10)] if False else None
 sb=sorted(dbits0)
 def q7(q):
  if not sb: return 0.0
  h=(len(sb)-1)*q; lo=int(math.floor(h)); hi=min(lo+1,len(sb)-1)
  return sb[lo]+(h-lo)*(sb[hi]-sb[lo])
 deciles=[r12(q7(q/10)) for q in range(1,10)]
 root_tokens=sum(1 for r in recs0 if r[1]==0)
 tc_vals=[v for st in states0 for v in st[5].values()]
 out_deg=[len(st[3]) for st in states0]
 reach=set(); stack=[0]
 while stack:
  u=stack.pop()
  if u in reach: continue
  reach.add(u)
  stack.append(states0[u][4]); stack.extend(states0[u][3].values())
 Cs=[st[2] for st in states0]; bs=[st[0] for st in states0]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Bdmc0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,S,clones0,S/N if N else 0.0,
  root_tokens,root_tokens/N if N else 0.0,N-root_tokens,
  (N-root_tokens)/N if N else 0.0,
  sum(out_deg),max(out_deg) if out_deg else 0,
  sum(out_deg)/S if S else 0.0,len(reach),len(reach)/S if S else 0.0,
  cur0,states0[cur0][6],states0[cur0][2],
  sum(Cs),sum(bs),
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0,Bppm0,Bctw0,Brep0)
 comp_rows=[tuple(r12(v) for v in (Bdmc0-Tx,Bdmc0/Tx if Tx else 0.0,Tx-Bdmc0)) for Tx in totals]
 dist=(stats(dbits0),deciles,band_rows,
  sorted(collections.Counter(visits).items()),stats(visits),
  tuple(r12(v) for v in (sum(1 for v in visits if v==0),sum(1 for v in visits if v==0)/S if S else 0.0,
   sum(1 for v in visits if v==1),sum(1 for v in visits if v==1)/S if S else 0.0,
   sum(1 for v in visits if v==2),sum(1 for v in visits if v==2)/S if S else 0.0,
   sum(1 for v in visits if 3<=v<=5),sum(1 for v in visits if 3<=v<=5)/S if S else 0.0,
   sum(1 for v in visits if 6<=v<=10),sum(1 for v in visits if 6<=v<=10)/S if S else 0.0,
   sum(1 for v in visits if v>10),sum(1 for v in visits if v>10)/S if S else 0.0)),
  sorted(collections.Counter(tc_vals).items()),
  stats(Cs),stats(bs))
 cw_top=(recs0[:10],recs0[-10:])
 cw_bot=()
 state_rows=[(i,st[6],r12(st[2]),r12(st[0]),len(st[3]),st[4])
  for i,st in enumerate(states0)]
 max_ids=sorted(state_rows,key=lambda r:(-r[1],r[0]))[:10]
 min_ids=sorted(state_rows,key=lambda r:(r[1],r[0]))[:10]
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  Bk,bk,stk,clk,_,_=dmc(x[:k])
  row=[k,Bk,Bk/k if k else 0.0,len(stk),clk]
  row+=[Bk/k-prev,(Bk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=Bk/k
 merges=pref
 def var_row(seq,**kw):
  B2,b2,st2,cl2,_,_=dmc(seq,**kw)
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,
   (B2/n-Hbits) if n else 0.0,len(st2),cl2,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,alpha0=0.1),var_row(x,alpha0=1.0),var_row(x,alpha0=2.0),
  var_row(x,T=2),var_row(x,T=3),var_row(x,T=6),var_row(x,T=8),
  var_row(x,T=float("inf")),
  var_row(x,beta=0.0),var_row(x,beta=0.25),var_row(x,beta=1.0),
  var_row(x,guard=False),var_row(x,reset_tc=False),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<=2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Bdmc0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Bdmc0/(2*N) if N else 0.0)),
  var_row(x,alpha0=1/V)]
 dd+=[tuple(r12(v) for v in (V1,math.ceil(math.log2(V1)) if V1>1 else 0)),
  tuple(r12(v) for v in (V-V1,math.ceil(math.log2(V-V1)) if V-V1>1 else 0))]
 grids=[]
 neigh=()
 sens=[]
 hap_ids=sorted(v for v,f in freq.items() if f==1)
 seqs=[x+["\x00newhapax"]]
 if hap_ids:
  _i=x.index(hap_ids[0]); seqs.append(x[:_i]+x[_i+1:])
 else: seqs.append(list(x))
 for seq2 in seqs:
  B2,b2,st2,cl2,_,_=dmc(seq2)
  n2=len(seq2)
  sens.append(tuple(r12(v) for v in (B2/n2 if n2 else 0.0,
   (B2/n2-base) if n2 else 0.0,(B2/n2)/base if n2 and base else 0.0,
   len(st2),cl2)))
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
 ent_comps=[(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
 spectrum=[]; ct=0; ck=0; cs1=0.0; cs2=0.0; _cum_cov=[0.0]
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs; qk=0.0
  sh1=(obs*(k/N)*(-math.log(k/N))/H) if N and H and k<N else 0.0
  sh2=(obs*(-qk*math.log(qk))/base) if qk>0 and base else 0.0
  cs1+=sh1; cs2+=sh2
  ids_k=[v for v,f in freq.items() if f==k]
  ib=sum(dbits0[i] for i in range(N) if x[i] in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/Bdmc0) if Bdmc0 else 0.0,r12(_cum_cov[0]+(ib/Bdmc0 if Bdmc0 else 0.0)),r12(ib/(k*obs)) if obs else 0.0))
  _cum_cov[0]+=ib/Bdmc0 if Bdmc0 else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(dbits0[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/Bdmc0) if Bdmc0 else 0.0,r12(_cum_cov[0]+(ib_g/Bdmc0 if Bdmc0 else 0.0)),r12(ib_g/gttok) if gttok else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   B2,b2,st2,cl2,_,_=dmc(seq2)
   return Hb2,B2/N2 if N2 else 0.0,len(st2),len(st2)-len(states0),(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(r12(sum(dbits0[i] for i in range(N) if x[i]==v)),r12(sum(dbits0[i] for i in range(N) if x[i]==v)/Bdmc0) if Bdmc0 else 0.0,r12(sum(dbits0[i] for i in range(N) if x[i]==v)/f),sum(1 for r in recs0 if r[0]==v and r[1]==0),r12(sum(1 for r in recs0 if r[0]==v and r[1]==0)/f),sum(1 for r in recs0 if r[0]==v and r[1]!=0),r12(sum(1 for r in recs0 if r[0]==v and r[1]!=0)/f)),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-len(states0)),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-len(states0)),r12(At),r12(Rt)))
  E.append((v,f,Ht-base,Ho-base))
 agg=(len(E),summ([e[2] for e in E]),summ([e[3] for e in E]))
 db=[sorted(e[0] for e in E if e[2]<-0.1),
  sorted(e[0] for e in E if -0.1<=e[2]<-0.01),
  sorted(e[0] for e in E if -0.01<=e[2]<0),
  sorted(e[0] for e in E if 0<=e[2]<0.01),
  sorted(e[0] for e in E if 0.01<=e[2]<0.1),
  sorted(e[0] for e in E if e[2]>=0.1)]
 _dmap={d[0]:d for d in detail}
 agg2=(tuple(len(v) for v in db),tuple(db),
  [(e[0],e[1],_dmap[e[0]][3],_dmap[e[0]][4][2],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(e[0],e[1],_dmap[e[0]][3],_dmap[e[0]][4][2],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 2595.102569979442, 7.289613960616, 1.225728188893, 1.202135764926, 0.831852798308, 14, 13, 0.039325842697, 25, 0.070224719101, 331, 0.929775280899, 13, 1, 0.928571428571, 14, 1.0, 13, 4, 31.433959960938, 780.566040039062, 0.999938964844, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079), [(103.102569979442, 1.041373422945, -103.102569979442), (-252.897430020558, 0.911201745077, 252.897430020558), (419.102569979442, 1.192602283998, -419.102569979442), (436.359235245963, 1.202135764926, -436.359235245963), (434.359235245963, 1.201023059178, -434.359235245963), (-224.897430020558, 0.920249138291, 224.897430020558), (458.300995912025, 1.214479903737, -458.300995912025), (223.572475666354, 1.09427351405, -223.572475666354), (358.428513182223, 1.160250668663, -358.428513182223), (-12.897430020558, 0.995054666403, 12.897430020558)], ((7.289613960616, 5.559865955984, 4.093866881115, 2.642106407825, 18.879409746295), [4.042333473789, 4.402098443571, 4.764910473264, 5.185866545311, 5.559865955984, 6.001755459605, 7.097686103701, 9.891783703218, 14.566330546441], [(0, 1, 0, 0.0), (1, 2, 0, 0.0), (2, 4, 33, 0.092696629213), (4, 6, 180, 0.505617977528), (6, 8, 49, 0.137640449438), (8, 10, 23, 0.064606741573), (10, None, 71, 0.199438202247)], [(4, 1), (9, 1), (16, 1), (19, 1), (22, 1), (24, 1), (25, 2), (26, 1), (32, 2), (34, 1), (42, 1), (46, 1)], (25.428571428571, 25.0, 11.120857403445, 4, 46), (0, 0.0, 0, 0.0, 0, 0.0, 1, 0.071428571429, 1, 0.071428571429, 12, 0.857142857143), [(0, 13), (1, 126), (2, 50), (3, 26)], (55.754717145647, 57.603759765625, 12.253010355741, 31.433959960938, 75.0), (0.071424211775, 0.005859375, 0.13677757745, 6.1035156e-05, 0.5)), ([('EXPECTED_SUBSCRIBE', 0, 0.01, 6.643856189775, False), ('EXPECTED_PUBLISH', 0, 0.009803921569, 6.672425341971, False), ('EXPECTED_SUBSCRIBE', 0, 0.028846153846, 5.11547721742, False), ('ROS2_ARTIFACT_NAMES', 0, 0.009433962264, 6.727920454563, False), ('ROS2_ARTIFACT_SUFFIXES', 0, 0.009259259259, 6.754887502163, False), ('REQUIRED', 0, 0.009090909091, 6.781359713525, False), ('read', 0, 0.008928571429, 6.807354922058, False), ('root', 0, 0.008771929825, 6.832890014165, False), ('Path', 0, 0.008620689655, 6.857980995128, False), ('rel', 0, 0.008474576271, 6.882643049362, False)], [('errors', 12, 0.055522249367, 4.170790172929, False), ('error', 12, 2.447873e-06, 18.640040121813, False), ('errors', 12, 0.072998008207, 3.775999090013, False), ('print', 12, 0.054226621668, 4.20485489688, False), ('error', 12, 0.018917371287, 5.724144560678, False), ('print', 12, 0.070777228373, 3.820570922646, True), ('__name__', 13, 2.224803e-06, 18.777890978235, False), ('exit', 13, 2.146558e-06, 18.829543130173, False), ('sys', 13, 2.07363e-06, 18.879409746295, False), ('main', 13, 0.008280689088, 6.916033456234, False)]), (), [(8, 46, 61.88671875, 0.001953125, 1, 8), (3, 42, 72.375, 0.0625, 1, 3), (2, 34, 60.75, 0.125, 1, 2), (9, 32, 62.943359375, 0.0009765625, 1, 9), (11, 32, 59.73583984375, 0.000244140625, 1, 11), (4, 26, 62.1875, 0.03125, 1, 4), (0, 25, 75.0, 0.5, 1, 0), (12, 25, 54.867919921875, 0.000122070312, 1, 12), (10, 24, 55.4716796875, 0.00048828125, 1, 10), (5, 22, 53.09375, 0.015625, 1, 5)], [(13, 4, 31.433959960938, 6.1035156e-05, 0, 13), (7, 9, 31.7734375, 0.00390625, 1, 7), (1, 16, 53.5, 0.25, 1, 1), (6, 19, 45.546875, 0.0078125, 1, 6), (5, 22, 53.09375, 0.015625, 1, 5), (10, 24, 55.4716796875, 0.00048828125, 1, 10), (0, 25, 75.0, 0.5, 1, 0), (12, 25, 54.867919921875, 0.000122070312, 1, 12), (4, 26, 62.1875, 0.03125, 1, 4), (9, 32, 62.943359375, 0.0009765625, 1, 9)], [(1, 0.0, 0.0, 1, 0, 0.0, 0.0), (2, 3.0, 1.5, 1, 0, 1.5, 0.0), (4, 8.299208018387, 2.074802004597, 1, 0, 0.574802004597, 1.383201336398), (8, 28.186787132638, 3.52334839158, 1, 0, 1.448546386983, 1.698161262508), (16, 68.222960745192, 4.263935046574, 1, 0, 0.740586654995, 1.210193989548), (32, 142.247434439246, 4.445232326226, 2, 1, 0.181297279652, 1.042518771433), (64, 324.482767921091, 5.070043248767, 3, 2, 0.624810922541, 1.140557540458), (128, 701.920212520325, 5.483751660315, 5, 4, 0.413708411548, 1.081598596156), (256, 1704.730245107397, 6.659102519951, 10, 9, 1.175350859636, 1.214333349218), (356, 2595.102569979442, 7.289613960616, 14, 13, 0.630511440666, 1.094684146817)], [(7.767195084889, 1.703309313166, 14, 13, 0.477581124273, 1.065515283368), (7.12326565971, 1.059379887987, 14, 13, -0.166348300906, 0.977180094611), (6.981300124353, 0.91741435263, 14, 13, -0.308313836263, 0.95770505298), (12.369707335048, 6.305821563325, 50, 49, 5.080093374431, 1.696894705519), (8.821844329978, 2.757958558255, 26, 25, 1.532230369362, 1.210193623097), (6.762671215286, 0.698785443563, 7, 6, -0.526942745331, 0.927713216615), (6.598291125047, 0.534405353324, 5, 4, -0.691322835569, 0.90516331327), (6.541897298175, 0.478011526451, 1, 0, -0.747716662442, 0.897427124882), (2.045184894609, -4.018700877114, 14, 13, -5.244429066007, 0.280561481809), (8.933697909586, 2.869812137863, 14, 13, 1.64408394897, 1.225537862204), (6.541897298175, 0.478011526451, 14, 13, -0.747716662442, 0.897427124882), (7.289613960616, 1.225728188893, 14, 13, 0.0, 1.0), (7.289613960616, 1.225728188893, 14, 13, 0.0, 1.0), (6.85825704052, 0.794371268797, 14, 13, -0.431356920096, 0.940825821172), (6.182424240805, 0.118538469082, 16, 15, -1.107189719811, 0.848114080417), (6.333498768954, 0.269612997231, 14, 13, -0.956115191662, 0.868838707121), (5.478409812987, -0.585475958736, 25, 24, -1.81120414763, 0.751536342334), (8.039184607447, 1.975298835724, 35, 34, 0.749570646831, 1.102827207432), (7.967194997395, 1.903309225671, 25, 24, 0.677581036778, 1.092951566494), (7.366425401047, 1.302539629324, 17, 16, 0.076811440431, 1.010537106745)], 0.5979897507806657, [], [(7.32431121252, 0.034697251904, 1.004759820217, 14, 13), (7.256403081573, -0.033210879043, 0.995444082605, 14, 13)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(1.261956924906, 1.208110273249, 0.036228736013, 1.004969911467, 16.896688472049), (-5.148155434645, 0.151013784156, -6.373883623538, 0.125621238933, -68.930069535741), (0.218906522651, 1.036100040616, -1.006821666242, 0.861882718114, 2.93099965992), (0.597715616797, 1.098569735529, -0.628012572096, 0.913848308636, 8.002978843865), (-4.061076782959, 0.330284748783, -5.286804971852, 0.274748292514, -54.374874378416), (-0.061634159174, 0.989835864082, -1.287362348067, 0.823397733402, -0.825236714702), (-5.178731710099, 0.145971427389, -6.404459898992, 0.121426740347, -69.339463700301), (1.857462542883, 1.306315556197, 0.63173435399, 1.086662250896, 24.870077033685), (-1.183196576925, 0.804878155449, -2.408924765818, 0.669540145907, -15.842144503458), (0.048473778839, 1.007993847619, -1.177254410055, 0.838502502819, 0.649028761547), (-6.015411992885, 0.007993847619, -7.241140181778, 0.006649704511, -80.542006203878), (0.458586138389, 1.075625787763, -0.767142050504, 0.894762321482, 6.140135978523), (0.936114228277, 1.154375307108, -0.289613960616, 0.960270329515, 12.533890957192), (-0.0, 1.0, -1.225728188893, 0.831852798308, -0.0), (0.005617977528, 1.000926464933, -1.220110211365, 0.832623480755, 0.075220646808), (0.478011526451, 1.078829243235, -0.747716662442, 0.897427124882, 6.400227843829), (-0.552504742093, 0.908886024095, -1.778232930986, 0.756059382487, -7.397638003508), (0.209358937095, 1.034525541044, -1.016369251798, 0.860572966238, 2.803164410067), (-0.200160245632, 0.96699142214, -1.425888434525, 0.804394520447, -2.68000059922), (0.185427390534, 1.030578971556, -1.040300798359, 0.857290001366, 2.48273834883), (0.105689165948, 1.017429280486, -1.120039022945, 0.846351394052, 1.415101321329), (0.0, 1.0, -1.225728188893, 0.831852798308, 0.0), (0.132422115864, 1.021837831524, -1.093306073029, 0.85001865957, 1.773036142836), (-0.386176480156, 0.936315343875, -1.611904669049, 0.778876538901, -5.170623142241), (0.323094682086, 1.05328178898, -0.902633506807, 0.87617540357, 4.326003592074), (-0.179917979484, 0.970329589597, -1.405646168377, 0.807171384387, -2.408971328464), (0.068375938267, 1.011275927819, -1.157352250627, 0.841232710418, 0.915504249847), (-0.03606102124, 0.994053149647, -1.261789210133, 0.826905894201, -0.482830934911), (-0.165055669796, 0.972780544356, -1.390783858689, 0.809210217962, -2.209975774957), (0.194371837518, 1.03205400709, -1.031356351375, 0.858517013802, 2.602498010404), (0.20059945091, 1.033081007536, -1.025128737983, 0.859371326997, 2.685881239524), (0.182542676731, 1.030103251216, -1.043185512163, 0.85689427207, 2.444114122042), (0.286619376895, 1.047266618747, -0.939108811998, 0.871171667379, 3.837625695358), (0.23295597089, 1.038416945777, -0.992772218003, 0.863810042155, 3.119111587846), (0.300947414782, 1.049629466338, -0.924780774111, 0.873137208759, 4.029467736727), (-5.989199129604, 0.012316630776, -7.214927318498, 0.010245623777, -80.191034965426), (0.283846761709, 1.046809384674, -0.941881427184, 0.870791315936, 3.80050238779), (-6.032763373653, 0.005132418261, -7.258491562546, 0.004269416493, -80.774328614906), (-4.652313128904, 0.232783514723, -5.878041317797, 0.193641618122, -62.291100482196), (-0.529216437397, 0.912726516079, -1.75494462629, 0.75925410649, -7.085824484574), (-5.970677946048, 0.015370973198, -7.196406134941, 0.012786387068, -79.94304974302)], [(55.363120125424, 1.827578215845, -34.195215528304, 0.781438890614), (53.768917226873, 1.803747774434, -35.789418426854, 0.771249431395), (64.253372458864, 1.960471361098, -25.304963194864, 0.838261559595), (114.682513718101, 2.71429554325, 25.124178064374, 1.160582939611), (80.511444023072, 2.203500038451, -9.046891630656, 0.942176160005), (54.102250560206, 1.808730503093, -35.456085093521, 0.773379954686), (54.102250560206, 1.808730503093, -35.456085093521, 0.773379954686), (65.012362919757, 1.971816891662, -24.54597273397, 0.843112700159), (74.026225872756, 2.106557791445, -15.532109780971, 0.900725435053), (48.870747454563, 1.730529021736, -40.687588199164, 0.739942437043), (42.978793770083, 1.642455002298, -46.579541883644, 0.702283603378), (-50.046486925309, 0.251895805996, -139.604822579036, 0.107706021817), (-61.597760039762, 0.079225227222, -151.156095693489, 0.033875252579), (-66.616850563389, 0.004198928645, -156.175186217116, 0.001795384796)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.188536482933, 0.188536482933, 15.289734731042), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.168734184904, 0.357270667837, 9.519185149739), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.127834278338, 0.485104946174, 7.8986443868), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.110793023754, 0.595897969929, 7.187981517026), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.090969173379, 0.686867143307, 6.744981017818), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.012488069691, 0.699355212999, 5.401303624971), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.033645800859, 0.733001013858, 6.236736019945), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.034606324573, 0.767607338431, 5.612935114827), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.036647403018, 0.80425474145, 5.283542764233), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.80425474145, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.19574525855, 1.0, 4.747467509583)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (28.507539875835, 0.010985130301, 5.701507975167, 1, 0.2, 4, 0.8), 0.059908607, 0.014253212128, 7.293312865344, 0.003698904728, 1.000507421209, 6.063201619417, -0.000684152306, 14, 0, 0, 0.003698904728, 7.290082851357, 0.000468890741, 1.000064323124, 6.042198655586, -0.021687116137, 14, 0, 0, 0.000468890741), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (22.426581445324, 0.008641886338, 5.606645361331, 2, 0.5, 2, 0.5), 0.050434116514, 0.011999079885, 7.294745887919, 0.005131927302, 1.00070400536, 6.062174780046, -0.001710991677, 14, 0, 0, 0.005131927302, 7.290108349519, 0.000494388903, 1.000067820999, 6.042903872357, -0.020981899366, 14, 0, 0, 0.000494388903), ('Path', 8, 0.022471910112, 5.475733430966, (49.391300560634, 0.019032504199, 6.173912570079, 2, 0.25, 6, 0.75), 0.085291891892, 0.020292300035, 7.294097585066, 0.004483624449, 1.000615070218, 6.065282957646, 0.001397185922, 14, 0, 0, 0.004483624449, 7.283290816179, -0.006323144437, 0.999132581715, 6.044616580071, -0.019269191652, 14, 0, 0, -0.006323144437), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (58.659054744817, 0.022603751938, 5.332641340438, 1, 0.090909090909, 10, 0.909090909091), 0.107436488872, 0.025560852487, 7.294794599603, 0.005180638987, 1.000710687701, 6.066651834577, 0.002766062854, 14, 0, 0, 0.005180638987, 7.302402502477, 0.012788541861, 1.001754351044, 6.052006120113, -0.01187965161, 14, 0, 0, 0.012788541861), ('_', 3, 0.008426966292, 6.890770930245, (27.78213647234, 0.010705602466, 9.260712157447, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.292481294433, 0.002867333817, 1.000393345084, 6.060793864566, -0.003091907158, 14, 0, 0, 0.002867333817, 7.262872875283, -0.026741085333, 0.996331618454, 6.044649361406, -0.019236410317, 14, 0, 0, -0.026741085333), ('append', 16, 0.044943820225, 4.475733430966, (68.290136696801, 0.026315004843, 4.26813354355, 0, 0.0, 16, 1.0), 0.139431101511, 0.033172880603, 7.295712385379, 0.006098424762, 1.000836590908, 6.0682354239, 0.004349652177, 14, 0, 0, 0.006098424762, 7.257239673952, -0.032374286665, 0.995558847582, 6.072279857636, 0.008394085913, 13, -1, -1, -0.032374286665), ('args', 4, 0.011235955056, 6.475733430966, (32.22914968377, 0.012419219979, 8.057287420943, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.294750232903, 0.005136272286, 1.000704601412, 6.062174780046, -0.001710991677, 14, 0, 0, 0.005136272286, 7.271274923928, -0.018339036688, 0.997484223885, 6.042903872357, -0.020981899366, 14, 0, 0, -0.018339036688), ('artifacts', 4, 0.011235955056, 6.475733430966, (27.161938890184, 0.010466614771, 6.790484722546, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.293450414488, 0.003836453871, 1.000526290403, 6.062174780046, -0.001710991677, 14, 0, 0, 0.003836453871, 7.280246842096, -0.00936711852, 0.998715004859, 6.042903872357, -0.020981899366, 14, 0, 0, -0.00936711852), ('base', 5, 0.01404494382, 6.153805336079, (34.430048091833, 0.013267316865, 6.886009618367, 0, 0.0, 5, 1.0), 0.059908607, 0.014253212128, 7.296200675975, 0.006586715359, 1.000903575333, 6.063201619417, -0.000684152306, 14, 0, 0, 0.006586715359, 7.27485173919, -0.014762221426, 0.997974896681, 6.042198655586, -0.021687116137, 14, 0, 0, -0.014762221426), ('bool', 3, 0.008426966292, 6.890770930245, (26.342089151656, 0.010150692869, 8.780696383885, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.291741277569, 0.002127316953, 1.000291828479, 6.060793864566, -0.003091907158, 14, 0, 0, 0.002127316953, 7.260413794574, -0.029200166043, 0.995994278133, 6.044649361406, -0.019236410317, 14, 0, 0, -0.029200166043), ('check', 5, 0.01404494382, 6.153805336079, (39.729138041656, 0.01530927467, 7.945827608331, 1, 0.2, 4, 0.8), 0.059908607, 0.014253212128, 7.292014396667, 0.002400436051, 1.00032929536, 6.063201619417, -0.000684152306, 14, 0, 0, 0.002400436051, 7.265898760886, -0.02371519973, 0.996746713906, 6.042198655586, -0.021687116137, 14, 0, 0, -0.02371519973), ('documented', 3, 0.008426966292, 6.890770930245, (19.480393865956, 0.007506598811, 6.493464621985, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293452690969, 0.003838730352, 1.000526602694, 6.060793864566, -0.003091907158, 14, 0, 0, 0.003838730352, 7.282323331642, -0.007290628975, 0.998999860759, 6.044649361406, -0.019236410317, 14, 0, 0, -0.007290628975), ('dst', 3, 0.008426966292, 6.890770930245, (24.499123463453, 0.009440522216, 8.166374487818, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293647773091, 0.004033812475, 1.000553364348, 6.060793864566, -0.003091907158, 14, 0, 0, 0.004033812475, 7.268757762344, -0.020856198272, 0.997138915945, 6.044649361406, -0.019236410317, 14, 0, 0, -0.020856198272), ('errors', 23, 0.064606741573, 3.952171474909, (102.295255743939, 0.039418579029, 4.447619814954, 1, 0.04347826087, 22, 0.95652173913), 0.176986066975, 0.04210780525, 7.296214990644, 0.006601030028, 1.00090553904, 6.069750320557, 0.005864548834, 14, 0, 0, 0.006601030028, 7.201565770338, -0.088048190278, 0.98792141933, 6.113384848449, 0.049499076726, 13, -1, -1, -0.088048190278), ('failures', 5, 0.01404494382, 6.153805336079, (35.096704714351, 0.013524207143, 7.01934094287, 0, 0.0, 5, 1.0), 0.059908607, 0.014253212128, 7.293387907418, 0.003773946801, 1.000517715591, 6.063201619417, -0.000684152306, 14, 0, 0, 0.003773946801, 7.270123476553, -0.019490484063, 0.997326266635, 6.042198655586, -0.021687116137, 14, 0, 0, -0.019490484063), ('findall', 3, 0.008426966292, 6.890770930245, (19.447659676881, 0.007493984978, 6.482553225627, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293651169575, 0.004037208959, 1.000553830282, 6.060793864566, -0.003091907158, 14, 0, 0, 0.004037208959, 7.282803208414, -0.006810752202, 0.999065690963, 6.044649361406, -0.019236410317, 14, 0, 0, -0.006810752202), ('list', 7, 0.019662921348, 5.668378508909, (41.230248124374, 0.015887714267, 5.890035446339, 2, 0.285714285714, 5, 0.714285714286), 0.077256022676, 0.018380438714, 7.296058919669, 0.006444959052, 1.000884128993, 6.064700405264, 0.000814633541, 14, 0, 0, 0.006444959052, 7.289161223984, -0.000452736632, 0.999937892921, 6.043168377395, -0.020717394328, 14, 0, 0, -0.000452736632), ('main', 5, 0.01404494382, 6.153805336079, (37.950009803078, 0.014623703218, 7.590001960616, 0, 0.0, 5, 1.0), 0.059908607, 0.014253212128, 7.294787326996, 0.00517336638, 1.000709690034, 6.063201619417, -0.000684152306, 14, 0, 0, 0.00517336638, 7.266657076931, -0.022956883685, 0.99685074082, 6.042198655586, -0.021687116137, 14, 0, 0, -0.022956883685), ('missing', 4, 0.011235955056, 6.475733430966, (30.752761453989, 0.011850306732, 7.688190363497, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.295126780102, 0.005512819485, 1.000756256712, 6.062174780046, -0.001710991677, 14, 0, 0, 0.005512819485, 7.271047466836, -0.018566493781, 0.997453020986, 6.042903872357, -0.020981899366, 14, 0, 0, -0.018566493781), ('name', 4, 0.011235955056, 6.475733430966, (30.715569371516, 0.011835975089, 7.678892342879, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.292018627402, 0.002404666786, 1.000329875738, 6.062174780046, -0.001710991677, 14, 0, 0, 0.002404666786, 7.266681384073, -0.022932576543, 0.996854075309, 6.042903872357, -0.020981899366, 14, 0, 0, -0.022932576543), ('needle', 3, 0.008426966292, 6.890770930245, (25.828007294672, 0.009952595937, 8.609335764891, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293884871767, 0.004270911151, 1.000585889894, 6.060793864566, -0.003091907158, 14, 0, 0, 0.004270911151, 7.266642089725, -0.022971870892, 0.996848684853, 6.044649361406, -0.019236410317, 14, 0, 0, -0.022971870892), ('ok', 9, 0.025280898876, 5.305808429524, (49.000761548848, 0.018882013419, 5.444529060983, 0, 0.0, 9, 1.0), 0.092975717364, 0.022120404542, 7.296276508548, 0.006662547931, 1.000913978157, 6.065792280089, 0.001906508366, 14, 0, 0, 0.006662547931, 7.301243960662, 0.011630000045, 1.001595420568, 6.046606141692, -0.017279630031, 14, 0, 0, 0.011630000045), ('parser', 4, 0.011235955056, 6.475733430966, (31.726981300361, 0.012225713799, 7.93174532509, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.29763394495, 0.008019984333, 1.001100193285, 6.062174780046, -0.001710991677, 14, 0, 0, 0.008019984333, 7.272150966272, -0.017462994345, 0.997604400667, 6.042903872357, -0.020981899366, 14, 0, 0, -0.017462994345), ('path', 8, 0.022471910112, 5.475733430966, (40.415661276594, 0.015573820374, 5.051957659574, 0, 0.0, 8, 1.0), 0.085291891892, 0.020292300035, 7.288898621458, -0.000715339158, 0.999901868719, 6.065282957646, 0.001397185922, 14, 0, 0, -0.000715339158, 7.164397336544, -0.125216624072, 0.982822598735, 6.044616580071, -0.019269191652, 13, -1, -1, -0.125216624072), ('print', 7, 0.019662921348, 5.668378508909, (46.084056154852, 0.017758086593, 6.58343659355, 0, 0.0, 7, 1.0), 0.077256022676, 0.018380438714, 7.292367609365, 0.002753648749, 1.000377749599, 6.064700405264, 0.000814633541, 14, 0, 0, 0.002753648749, 7.288179899592, -0.001434061025, 0.999803273392, 6.043168377395, -0.020717394328, 13, -1, -1, -0.001434061025), ('published', 3, 0.008426966292, 6.890770930245, (18.974652267211, 0.007311715724, 6.32488408907, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293651169575, 0.004037208959, 1.000553830282, 6.060793864566, -0.003091907158, 14, 0, 0, 0.004037208959, 7.285765539845, -0.003848420771, 0.99947206796, 6.044649361406, -0.019236410317, 14, 0, 0, -0.003848420771), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (27.284722256567, 0.010513928263, 6.821180564142, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.29257751751, 0.002963556894, 1.000406545108, 6.062174780046, -0.001710991677, 14, 0, 0, 0.002963556894, 7.278158718789, -0.011455241828, 0.998428553022, 6.042903872357, -0.020981899366, 14, 0, 0, -0.011455241828), ('re', 5, 0.01404494382, 6.153805336079, (30.791595740485, 0.011865271183, 6.158319148097, 0, 0.0, 5, 1.0), 0.059908607, 0.014253212128, 7.295313185712, 0.005699225095, 1.000781828109, 6.063201619417, -0.000684152306, 14, 0, 0, 0.005699225095, 7.284035631532, -0.005578329085, 0.999234756585, 6.042198655586, -0.021687116137, 14, 0, 0, -0.005578329085), ('read', 6, 0.016853932584, 5.890770930245, (32.407821749823, 0.012488069691, 5.401303624971, 1, 0.166666666667, 5, 0.833333333333), 0.068817493173, 0.016372778094, 7.293660259725, 0.004046299108, 1.000555077283, 6.064019912531, 0.000134140808, 14, 0, 0, 0.004046299108, 7.294194007658, 0.004580047042, 1.000628297612, 6.042331135586, -0.021554636137, 14, 0, 0, 0.004580047042), ('read_text', 3, 0.008426966292, 6.890770930245, (26.731593004084, 0.01030078476, 8.910531001361, 1, 0.333333333333, 2, 0.666666666667), 0.040249874513, 0.009576086447, 7.292114191253, 0.002500230637, 1.000342985328, 6.060793864566, -0.003091907158, 14, 0, 0, 0.002500230637, 7.265330299508, -0.024283661108, 0.996668731535, 6.044649361406, -0.019236410317, 14, 0, 0, -0.024283661108), ('rel', 16, 0.044943820225, 4.475733430966, (74.647645507569, 0.028764815068, 4.665477844223, 2, 0.125, 14, 0.875), 0.139431101511, 0.033172880603, 7.296547217286, 0.006933256669, 1.000951114381, 6.0682354239, 0.004349652177, 14, 0, 0, 0.006933256669, 7.35046317859, 0.060849217973, 1.008347385513, 6.072279857636, 0.008394085913, 14, 0, 0, 0.060849217973), ('replace', 3, 0.008426966292, 6.890770930245, (25.946091584684, 0.009998098682, 8.648697194895, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293884871767, 0.004270911151, 1.000585889894, 6.060793864566, -0.003091907158, 14, 0, 0, 0.004270911151, 7.266642089725, -0.022971870892, 0.996848684853, 6.044649361406, -0.019236410317, 14, 0, 0, -0.022971870892), ('root', 15, 0.042134831461, 4.568842835358, (76.019791583341, 0.029293559516, 5.067986105556, 3, 0.2, 12, 0.8), 0.133435977377, 0.031746545051, 7.297568248207, 0.007954287591, 1.001091180909, 6.067964294208, 0.004078522485, 14, 0, 0, 0.007954287591, 7.328000070364, 0.038386109748, 1.005265863179, 6.067544621821, 0.003658850097, 14, 0, 0, 0.038386109748), ('s', 5, 0.01404494382, 6.153805336079, (29.569299356401, 0.011394269999, 5.91385987128, 0, 0.0, 5, 1.0), 0.059908607, 0.014253212128, 7.295679682081, 0.006065721465, 1.000832104621, 6.063201619417, -0.000684152306, 14, 0, 0, 0.006065721465, 7.287648088342, -0.001965872275, 0.99973031874, 6.042198655586, -0.021687116137, 14, 0, 0, -0.001965872275), ('sdf', 4, 0.011235955056, 6.475733430966, (25.326715602502, 0.009759427583, 6.331678900625, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.295051738058, 0.005437777441, 1.000745962334, 6.062174780046, -0.001710991677, 14, 0, 0, 0.005437777441, 7.287859352826, -0.001754607791, 0.999759300314, 6.042903872357, -0.020981899366, 14, 0, 0, -0.001754607791), ('self_test', 3, 0.008426966292, 6.890770930245, (26.9649310643, 0.010390699534, 8.988310354767, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.291081179582, 0.001467218965, 1.000201275263, 6.060793864566, -0.003091907158, 14, 0, 0, 0.001467218965, 7.260487669596, -0.029126291021, 0.996004412418, 6.044649361406, -0.019236410317, 14, 0, 0, -0.029126291021), ('set', 3, 0.008426966292, 6.890770930245, (19.352238993703, 0.007457215456, 6.450746331234, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293651169575, 0.004037208959, 1.000553830282, 6.060793864566, -0.003091907158, 14, 0, 0, 0.004037208959, 7.282803208414, -0.006810752202, 0.999065690963, 6.044649361406, -0.019236410317, 14, 0, 0, -0.006810752202), ('shutil', 3, 0.008426966292, 6.890770930245, (27.019586657594, 0.010411760587, 9.006528885865, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.292481294433, 0.002867333817, 1.000393345084, 6.060793864566, -0.003091907158, 14, 0, 0, 0.002867333817, 7.262872875283, -0.026741085333, 0.996331618454, 6.044649361406, -0.019236410317, 14, 0, 0, -0.026741085333), ('sorted', 9, 0.025280898876, 5.305808429524, (46.103008207342, 0.0177653896, 5.122556467482, 0, 0.0, 9, 1.0), 0.092975717364, 0.022120404542, 7.285804673136, -0.00380928748, 0.999477436322, 6.065792280089, 0.001906508366, 14, 0, 0, -0.00380928748, 7.298069175031, 0.008455214415, 1.00115989879, 6.046606141692, -0.017279630031, 14, 0, 0, 0.008455214415), ('str', 13, 0.036516853933, 4.775293712825, (64.196117646492, 0.024737410532, 4.938162895884, 4, 0.307692307692, 9, 0.692307692308), 0.120870106332, 0.028756924118, 7.297455057991, 0.007841097374, 1.001075653308, 6.067360847171, 0.003475075448, 14, 0, 0, 0.007841097374, 7.323947792995, 0.034333832378, 1.00470996579, 6.05905587301, -0.004829898713, 14, 0, 0, 0.034333832378), ('subscribed', 3, 0.008426966292, 6.890770930245, (17.31467348139, 0.006672057468, 5.77155782713, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293651169575, 0.004037208959, 1.000553830282, 6.060793864566, -0.003091907158, 14, 0, 0, 0.004037208959, 7.285765539845, -0.003848420771, 0.99947206796, 6.044649361406, -0.019236410317, 14, 0, 0, -0.003848420771), ('target', 3, 0.008426966292, 6.890770930245, (26.05988726767, 0.01004194885, 8.686629089223, 0, 0.0, 3, 1.0), 0.040249874513, 0.009576086447, 7.293884871767, 0.004270911151, 1.000585889894, 6.060793864566, -0.003091907158, 14, 0, 0, 0.004270911151, 7.266642089725, -0.022971870892, 0.996848684853, 6.044649361406, -0.019236410317, 14, 0, 0, -0.022971870892), ('tmp', 4, 0.011235955056, 6.475733430966, (30.080311627992, 0.011591184093, 7.520077906998, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.294816231737, 0.005202271121, 1.000713655229, 6.062174780046, -0.001710991677, 14, 0, 0, 0.005202271121, 7.268124248754, -0.021489711863, 0.997052009616, 6.042903872357, -0.020981899366, 14, 0, 0, -0.021489711863), ('warnings', 13, 0.036516853933, 4.775293712825, (63.871021602396, 0.024612137625, 4.913155507877, 0, 0.0, 13, 1.0), 0.120870106332, 0.028756924118, 7.294096130766, 0.00448217015, 1.000614870715, 6.067360847171, 0.003475075448, 14, 0, 0, 0.00448217015, 7.228982090056, -0.06063187056, 0.991682430525, 6.05905587301, -0.004829898713, 13, -1, -1, -0.06063187056), ('work', 4, 0.011235955056, 6.475733430966, (29.814529048838, 0.011488767108, 7.45363226221, 0, 0.0, 4, 1.0), 0.050434116514, 0.011999079885, 7.293587682054, 0.003973721438, 1.000545120971, 6.062174780046, -0.001710991677, 14, 0, 0, 0.003973721438, 7.27027422278, -0.019339737837, 0.997346946225, 6.042903872357, -0.020981899366, 14, 0, 0, -0.019339737837)], (45, (-0.013914316772, -0.014762221426, -0.125216624072, 0.060849217973), (0.004325303808, 0.004270911151, -0.00380928748, 0.008019984333)), ((1, 23, 12, 4, 5, 0), (['path'], ['_', 'append', 'args', 'base', 'bool', 'check', 'dst', 'errors', 'failures', 'main', 'missing', 'name', 'needle', 'parser', 'rcl_hits', 'read_text', 'replace', 'self_test', 'shutil', 'target', 'tmp', 'warnings', 'work'], ['Path', 'artifacts', 'documented', 'findall', 'list', 'print', 'published', 're', 's', 'sdf', 'set', 'subscribed'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'read', 'sorted'], ['REQUIRED', 'ok', 'rel', 'root', 'str'], []), [('errors', 23, 3.952171474909, 4.447619814954, -0.088048190278, 0.006601030028), ('append', 16, 4.475733430966, 4.26813354355, -0.032374286665, 0.006098424762), ('rel', 16, 4.475733430966, 4.665477844223, 0.060849217973, 0.006933256669), ('root', 15, 4.568842835358, 5.067986105556, 0.038386109748, 0.007954287591), ('str', 13, 4.775293712825, 4.938162895884, 0.034333832378, 0.007841097374), ('warnings', 13, 4.775293712825, 4.913155507877, -0.06063187056, 0.00448217015), ('REQUIRED', 11, 5.016301812329, 5.332641340438, 0.012788541861, 0.005180638987), ('ok', 9, 5.305808429524, 5.444529060983, 0.011630000045, 0.006662547931), ('sorted', 9, 5.305808429524, 5.122556467482, 0.008455214415, -0.00380928748), ('Path', 8, 5.475733430966, 6.173912570079, -0.006323144437, 0.004483624449)], [('_', 3, 6.890770930245, 9.260712157447, -0.026741085333, 0.002867333817), ('bool', 3, 6.890770930245, 8.780696383885, -0.029200166043, 0.002127316953), ('documented', 3, 6.890770930245, 6.493464621985, -0.007290628975, 0.003838730352), ('dst', 3, 6.890770930245, 8.166374487818, -0.020856198272, 0.004033812475), ('findall', 3, 6.890770930245, 6.482553225627, -0.006810752202, 0.004037208959), ('needle', 3, 6.890770930245, 8.609335764891, -0.022971870892, 0.004270911151), ('published', 3, 6.890770930245, 6.32488408907, -0.003848420771, 0.004037208959), ('read_text', 3, 6.890770930245, 8.910531001361, -0.024283661108, 0.002500230637), ('replace', 3, 6.890770930245, 8.648697194895, -0.022971870892, 0.004270911151), ('self_test', 3, 6.890770930245, 8.988310354767, -0.029126291021, 0.001467218965)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-dmc inventory")
 if any("identifier-dmc" in t for t in md_texts): p.append("md identifier-dmc anchor divergence")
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
  self.assertTrue(problems(src,["identifier-dmc"]))
if __name__=="__main__": unittest.main()
