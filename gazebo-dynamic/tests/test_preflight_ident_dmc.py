import ast,collections,math,os,unittest
# Distinct case-sensitively; dynamic Markov compression profile.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 6601.417244099215, 9.194174434679, 2.449090632172, 1.363092691489, 0.733625824747, 31, 30, 0.043175487465, 18, 0.025069637883, 700, 0.974930362117, 30, 1, 0.967741935484, 31, 1.0, 30, 22, 48.570829358418, 1560.429170641582, 0.999999999534, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585), [(857.417244099215, 1.149271804335, -857.417244099215), (857.417244099215, 1.149271804335, -857.417244099215), (1731.417244099215, 1.355527154846, -1731.417244099215), (1758.447073899818, 1.363092691489, -1758.447073899818), (1756.447073899818, 1.362530007863, -1756.447073899818), (337.417244099215, 1.053866098994, -337.417244099215), (2124.859884623941, 1.474663835174, -2124.859884623941), (1744.648120949672, 1.359219900455, -1744.648120949672), (1683.172737634841, 1.342230390421, -1683.172737634841), (949.417244099215, 1.167978988694, -949.417244099215)], ((9.194174434679, 5.517698291423, 7.894362878285, 2.411748641199, 36.541354669565), [3.708832521076, 4.214162082127, 4.634421068902, 5.102155340482, 5.517698291423, 6.482049254791, 7.980694410432, 12.940431040472, 22.250102297355], [(0, 1, 0, 0.0), (1, 2, 0, 0.0), (2, 4, 110, 0.153203342618), (4, 6, 297, 0.41364902507), (6, 8, 96, 0.133704735376), (8, 10, 42, 0.058495821727), (10, None, 173, 0.240947075209)], [(12, 2), (13, 1), (14, 2), (15, 1), (16, 1), (17, 1), (18, 3), (19, 4), (20, 2), (22, 1), (25, 4), (26, 1), (27, 1), (29, 1), (31, 1), (32, 1), (35, 1), (42, 1), (45, 1), (46, 1)], (23.161290322581, 20.0, 9.069967365569, 12, 46), (0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0, 31, 1.0), [(0, 30), (1, 275), (2, 103), (3, 39)], (50.336424859406, 45.72265625, 15.740401398047, 30.266539469361, 104.5), (0.032258064501, 1.5258789e-05, 0.09855001495, 4.66e-10, 0.5)), ([('PASS', 0, 0.005780346821, 7.434628227637, False), ('WARN', 0, 0.005714285714, 7.451211111832, False), ('FAIL', 0, 0.005649717514, 7.467605550083, False), ('REQUIRED_FILES', 0, 0.005586592179, 7.483815777264, False), ('REQUIRED_MODULES', 0, 0.005524861878, 7.499845887083, False), ('TOOLS', 0, 0.005464480874, 7.515699838284, False), ('COLOUR_GROUPS', 0, 0.005405405405, 7.531381460516, False), ('COLOUR_MIN_COUNT', 0, 0.005347593583, 7.546894459888, False), ('dataclass', 0, 0.005291005291, 7.562242424221, False), ('Check', 0, 0.005235602094, 7.577428828036, False)], [('print', 30, 0.032407910881, 4.947510166907, False), ('render_text', 30, 0.000197430799, 12.306365311728, False), ('root', 30, 0.049983089545, 4.322416110009, False), ('checks', 30, 0.044658079124, 4.484934991847, False), ('strict', 30, 0.013396790926, 6.221968731588, False), ('args', 30, 0.057377838276, 4.123362574538, False), ('failed', 30, 0.037861085933, 4.723140398691, False), ('__name__', 30, 1.0474e-08, 26.508630527373, False), ('SystemExit', 30, 1e-11, 36.541354669565, False), ('main', 30, 0.005255321461, 7.572005269925, False)]), (), [(18, 46, 82.117052078247, 1.907349e-06, 1, 18), (17, 45, 72.234104156494, 3.814697e-06, 1, 17), (13, 42, 63.745666503906, 6.1035156e-05, 1, 13), (28, 35, 56.28331743367, 1.863e-09, 1, 28), (16, 32, 54.468208312988, 7.629395e-06, 1, 16), (3, 31, 53.5625, 0.0625, 1, 3), (20, 29, 62.529263019562, 4.76837e-07, 1, 20), (7, 27, 45.72265625, 0.00390625, 1, 7), (19, 26, 67.058526039124, 9.53674e-07, 1, 19), (5, 25, 46.890625, 0.015625, 1, 5)], [(2, 12, 45.125, 0.125, 1, 2), (24, 12, 30.533078938723, 2.9802e-08, 1, 24), (22, 13, 38.13231575489, 1.19209e-07, 1, 22), (1, 14, 66.25, 0.25, 1, 1), (6, 14, 37.4453125, 0.0078125, 1, 6), (25, 15, 30.266539469361, 1.4901e-08, 1, 25), (10, 16, 35.96533203125, 0.00048828125, 1, 10), (4, 17, 43.78125, 0.03125, 1, 4), (0, 18, 104.5, 0.5, 1, 0), (14, 18, 49.872833251953, 3.0517578e-05, 1, 14)], [(1, 0.0, 0.0, 1, 0, 0.0, 0.0), (2, 3.0, 1.5, 1, 0, 1.5, 0.0), (4, 10.906890595609, 2.726722648902, 1, 0, 1.226722648902, 1.817815099268), (8, 30.665530232633, 3.833191279079, 1, 0, 1.106468630177, 1.405787009773), (16, 72.530389270384, 4.533149329399, 1, 0, 0.69995805032, 1.182604519148), (32, 162.375726838254, 5.074241463695, 3, 2, 0.541092134296, 1.119363403889), (64, 331.461007596599, 5.179078243697, 4, 3, 0.104836780001, 1.020660581636), (128, 766.866586387741, 5.991145206154, 7, 6, 0.812066962457, 1.156797585255), (256, 1768.013789663937, 6.906303865875, 14, 13, 0.915158659721, 1.152751874346), (718, 6601.417244099215, 9.194174434679, 31, 30, 2.287870568804, 1.331272792689)], [(9.654237278823, 2.909153476317, 31, 30, 0.460062844144, 1.050038515955), (9.014600650032, 2.269516847526, 31, 30, -0.179573784646, 0.980468742907), (8.84615475575, 2.101070953243, 31, 30, -0.348019678929, 0.962147805504), (17.182753541157, 10.437669738651, 98, 97, 7.988579106478, 1.868873998773), (11.325233797623, 4.580149995117, 51, 50, 2.131059362944, 1.231783655845), (7.685831245318, 0.940747442812, 17, 16, -1.508343189361, 0.835945771958), (7.109866036947, 0.364782234441, 8, 7, -2.084308397731, 0.773301190603), (7.180860472394, 0.435776669888, 1, 0, -2.013313962284, 0.781022866535), (1.764922281417, -4.980161521089, 31, 30, -7.429252153261, 0.191960930691), (12.882910949619, 6.137827147113, 31, 30, 3.688736514941, 1.401203668817), (7.180860472394, 0.435776669888, 31, 30, -2.013313962284, 0.781022866535), (9.194174434679, 2.449090632172, 31, 30, 0.0, 1.0), (9.194174434679, 2.449090632172, 31, 30, 0.0, 1.0), (8.850049903876, 2.10496610137, 31, 30, -0.344124530803, 0.962571459434), (8.159576422235, 1.414492619729, 33, 32, -1.034598012444, 0.887472440316), (8.235656270967, 1.490572468461, 31, 30, -0.958518163711, 0.8957472288), (7.168246491025, 0.423162688519, 48, 47, -2.025927943654, 0.779650912864), (10.057835293198, 3.312751490691, 66, 65, 0.863660858519, 1.093935661614), (10.515175871626, 3.77009206912, 60, 59, 1.321001436947, 1.143678091636), (9.568142964621, 2.823059162114, 43, 42, 0.373968529942, 1.040674508908)], 0.6107434329284556, [], [(9.232867386239, 0.038692951561, 1.004208420434, 31, 30), (9.183692703787, -0.010481730891, 0.998859959536, 31, 30)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(1.126782492759, 1.167052408206, -1.322308139414, 0.856179785493, 19.38932075997), (-5.870431991921, 0.129672489801, -8.319522624094, 0.095131087277, -101.016557873823), (0.104838908447, 1.015543010512, -2.344251723725, 0.745028578653, 1.804035150589), (0.019218597424, 1.002849274818, -2.429872034749, 0.735716126335, 0.330707614289), (-4.94424814791, 0.266984919287, -7.393338780082, 0.195867031607, -85.079075928864), (-0.510324248919, 0.924341303405, -2.959414881092, 0.678120651058, -8.781500083184), (-5.945361966623, 0.118563661965, -8.394452598795, 0.086981364294, -102.305929445858), (1.979150180781, 1.293421140305, -0.469940451392, 0.948887150801, 34.056597376985), (-1.472593310173, 0.781679019373, -3.921683942345, 0.573459915275, -25.339925161621), (0.037646002508, 1.005581250524, -2.411444629665, 0.737720374266, 0.647800638229), (-6.707437799998, 0.005581250524, -9.156528432171, 0.004094549519, -115.419492064818), (0.491684999722, 1.072895313701, -1.95740563245, 0.787103709381, 8.460761711998), (1.254916197494, 1.186049014992, -1.194174434679, 0.870116186813, 21.594205480175), (0.0, 1.0, -2.449090632172, 0.733625824747, 0.0), (0.00278551532, 1.000412969713, -2.446305116852, 0.733928789993, 0.047932276526), (0.435776669888, 1.06460656126, -2.013313962284, 0.781022866535, 7.498708656262), (-0.424755749412, 0.937027357725, -2.873846381584, 0.687427468121, -7.30906410325), (0.117028987895, 1.017350264477, -2.332061644277, 0.746354426833, 2.013798225568), (-0.149010983907, 0.977908208664, -2.59810161608, 0.717418716108, -2.564134411302), (0.152263316386, 1.022573969552, -2.296827315786, 0.750186671777, 2.620099531505), (0.121880812774, 1.018069577242, -2.327209819399, 0.746882133254, 2.097286910775), (0.0, 1.0, -2.449090632172, 0.733625824747, 0.0), (0.118854667432, 1.017620932654, -2.330235964741, 0.746552995998, 2.045213948088), (-0.288570643003, 0.957217634139, -2.737661275176, 0.702239576307, -4.965633380939), (0.228275469108, 1.03384323691, -2.220815163065, 0.758454097337, 3.928092884478), (-0.15750412887, 0.976649047887, -2.606594761043, 0.716494963244, -2.71028179379), (0.092653593457, 1.013736462907, -2.356437038716, 0.743703248676, 1.594354060915), (-0.014538473218, 0.99784458227, -2.463629105391, 0.732044554637, -0.250173500568), (-0.146929002471, 0.978216875168, -2.596019634644, 0.717645161826, -2.528308325846), (0.212411400053, 1.031491291476, -2.23667923212, 0.756728649428, 3.655108945308), (0.172801912976, 1.025618942334, -2.276288719197, 0.752420542446, 2.973521278643), (0.158849406816, 1.023550397811, -2.290241225357, 0.750903004764, 2.733430915973), (0.19707867481, 1.029218121017, -2.252011957362, 0.755060992875, 3.391268204292), (0.170808028319, 1.025323336718, -2.278282603853, 0.752203678531, 2.939211135014), (0.290845648221, 1.043119649323, -2.158244983951, 0.765259513044, 5.004780959279), (-6.686970240576, 0.008615691611, -9.136060872749, 0.006320693864, -115.067292703047), (0.232103237456, 1.03441072702, -2.216987394716, 0.758870422737, 3.99395992518), (-6.722930859202, 0.003284309573, -9.172021491375, 0.002409454319, -115.686091782503), (-5.324541704921, 0.210604069449, -7.773632337093, 0.154504584145, -91.623048529806), (-0.719959631908, 0.893261573468, -3.16905026408, 0.65531975855, -12.388840194979), (-6.658682846018, 0.012809471167, -9.107773478191, 0.00939735885, -114.580532063726)], [(82.884477207213, 1.772681749895, -395.610416795499, 0.324624303767), (82.131415982723, 1.765661416482, -396.363478019988, 0.323338697456), (83.17769237595, 1.775415217214, -395.317201626761, 0.32512487299), (200.55717355848, 2.869672983902, -277.937720444231, 0.525512035363), (144.275553475717, 2.344993548647, -334.219340526994, 0.429429534158), (66.731415982723, 1.622096549461, -411.763478019988, 0.297048222583), (66.731415982723, 1.622096549461, -411.763478019988, 0.297048222583), (106.674312918656, 1.994459970698, -371.820581084055, 0.365237685455), (98.764746985081, 1.920723880994, -379.73014701763, 0.35173468257), (89.051457875514, 1.830172773243, -389.443436127197, 0.335152410929), (76.208520857169, 1.710445854724, -402.286373145542, 0.313227286711), (-81.114733810244, 0.243816495264, -559.609627812955, 0.044649165044), (-100.81228135932, 0.060188196918, -579.307175362031, 0.011022030052), (-107.027636942068, 0.002246203559, -585.522530944779, 0.000411338508)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.144774549737, 0.144774549737, 23.31017583277), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.215632304556, 0.360406854293, 14.52529401713), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.124264586513, 0.484671440806, 10.93763178983), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.100786467674, 0.58545790848, 9.24074341219), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.057980510563, 0.643438419043, 9.568838556252), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.036722090384, 0.680160509427, 8.080594690075), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.043469162856, 0.723629672283, 6.832335268199), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.024034557562, 0.747664229846, 6.610922614371), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.006186266768, 0.753850496613, 4.537569790867), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.047419653254, 0.801270149867, 6.260738333938), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.198729850133, 1.0, 5.535437382218)], [('Check', 33, 0.045961002786, 4.443445914465, (147.832794792915, 0.022394099528, 4.479781660391, 1, 0.030303030303, 32, 0.969696969697), 0.14155814241, 0.030277641617, 9.197844295037, 0.003669860359, 1.000399150613, 6.748264499571, 0.003180697065, 31, 0, 0, 0.003669860359, 9.228865512599, 0.034691077921, 1.003773158555, 6.788085771794, 0.043001969288, 30, -1, -1, 0.034691077921), ('FAIL', 19, 0.026462395543, 5.239912520379, (114.121938486521, 0.01728749059, 6.00641781508, 1, 0.052631578947, 18, 0.947368421053), 0.096112230094, 0.020557289099, 9.197759792397, 0.003585357719, 1.000389959723, 6.747130562041, 0.002046759535, 31, 0, 0, 0.003585357719, 9.241537866648, 0.04736343197, 1.005151461102, 6.747305510425, 0.002221707919, 31, 0, 0, 0.04736343197), ('Optional', 3, 0.004178272981, 7.902877533102, (43.351083876243, 0.006566935898, 14.450361292081, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.199269712186, 0.005095277507, 1.000554185429, 6.74308999687, -0.001993805636, 31, 0, 0, 0.005095277507, 9.16574598068, -0.028428453999, 0.996907992751, 6.734185324556, -0.01089847795, 31, 0, 0, -0.028428453999), ('PASS', 13, 0.018105849582, 5.787400315682, (93.173027362484, 0.014114094583, 7.16715595096, 1, 0.076923076923, 12, 0.923076923077), 0.072631981547, 0.015535136798, 9.197782129022, 0.003607694343, 1.000392389156, 6.746341431773, 0.001257629266, 31, 0, 0, 0.003607694343, 9.207608857059, 0.01343442238, 1.001461188547, 6.736382627783, -0.008701174723, 31, 0, 0, 0.01343442238), ('Path', 12, 0.016713091922, 5.902877533102, (74.805910450912, 0.011331795535, 6.233825870909, 0, 0.0, 12, 1.0), 0.068382667174, 0.014626257835, 9.197870214274, 0.003695779596, 1.000401969706, 6.746173559913, 0.001089757407, 31, 0, 0, 0.003695779596, 9.037364910533, -0.156809524145, 0.982944686849, 6.735083262681, -0.010000539825, 30, -1, -1, -0.156809524145), ('WARN', 14, 0.019498607242, 5.680485111765, (94.141054888139, 0.014260733931, 6.724361063439, 1, 0.071428571429, 13, 0.928571428571), 0.076774054808, 0.016421078134, 9.197730706731, 0.003556272052, 1.000386796235, 6.746496363775, 0.001412561269, 31, 0, 0, 0.003556272052, 9.215958276149, 0.02178384147, 1.002369309134, 6.737846384011, -0.007237418495, 31, 0, 0, 0.02178384147), ('action', 4, 0.005571030641, 7.487840033823, (46.306162860898, 0.007014579014, 11.576540715225, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.199282424332, 0.005107989653, 1.00055556806, 6.74377371374, -0.001310088766, 31, 0, 0, 0.005107989653, 9.17103757454, -0.023136860138, 0.997483530435, 6.732862933377, -0.012220869129, 31, 0, 0, -0.023136860138), ('add_argument', 5, 0.006963788301, 7.165911938936, (49.964281722253, 0.007568720454, 9.992856344451, 0, 0.0, 5, 1.0), 0.03458935694, 0.007398261487, 9.200677124467, 0.006502689789, 1.000707261955, 6.74428212096, -0.000801681546, 31, 0, 0, 0.006502689789, 9.177810107291, -0.016364327388, 0.998220141732, 6.732050926176, -0.01303287633, 31, 0, 0, -0.016364327388), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (41.902324588604, 0.006347474041, 10.475581147151, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.198298241693, 0.004123807015, 1.000448523904, 6.74377371374, -0.001310088766, 31, 0, 0, 0.004123807015, 9.178770633815, -0.015403800864, 0.998324612941, 6.732862933377, -0.012220869129, 31, 0, 0, -0.015403800864), ('append', 22, 0.030640668524, 5.028408415186, (111.462966269212, 0.016884702504, 5.066498466782, 0, 0.0, 22, 1.0), 0.106795816915, 0.022842384166, 9.199972645834, 0.005798211155, 1.000630639673, 6.747433012532, 0.002349210026, 31, 0, 0, 0.005798211155, 9.27670011051, 0.082525675832, 1.008975865796, 6.754449992292, 0.009366189786, 31, 0, 0, 0.082525675832), ('arg', 3, 0.004178272981, 7.902877533102, (18.931886312988, 0.002867851798, 6.310628770996, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.199269712186, 0.005095277507, 1.000554185429, 6.74308999687, -0.001993805636, 31, 0, 0, 0.005095277507, 9.200617022906, 0.006442588228, 1.000700725038, 6.734185324556, -0.01089847795, 31, 0, 0, 0.006442588228), ('args', 7, 0.009749303621, 6.680485111765, (60.479666864092, 0.009161618578, 8.639952409156, 0, 0.0, 7, 1.0), 0.045144729721, 0.009655933062, 9.200783755355, 0.006609320677, 1.000718859613, 6.745024197634, -5.9604872e-05, 31, 0, 0, 0.006609320677, 9.190149844397, -0.004024590281, 0.999562267356, 6.731585511038, -0.013498291468, 31, 0, 0, -0.004024590281), ('argv', 3, 0.004178272981, 7.902877533102, (43.894483167695, 0.006649251448, 14.631494389232, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.199357367522, 0.005182932844, 1.00056371922, 6.74308999687, -0.001993805636, 31, 0, 0, 0.005182932844, 9.165908692385, -0.028265742294, 0.996925690012, 6.734185324556, -0.01089847795, 31, 0, 0, -0.028265742294), ('attrib', 3, 0.004178272981, 7.902877533102, (32.864158632242, 0.004978348954, 10.954719544081, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.19812163225, 0.003947197572, 1.000429315062, 6.74308999687, -0.001993805636, 31, 0, 0, 0.003947197572, 9.178160451118, -0.01601398356, 0.998258246711, 6.734185324556, -0.01089847795, 31, 0, 0, -0.01601398356), ('b', 7, 0.009749303621, 6.680485111765, (32.435127942465, 0.00491335826, 4.633589706066, 0, 0.0, 7, 1.0), 0.045144729721, 0.009655933062, 9.199764638714, 0.005590204035, 1.000608015877, 6.745024197634, -5.9604872e-05, 31, 0, 0, 0.005590204035, 9.224784398299, 0.03060996362, 1.003329278103, 6.731585511038, -0.013498291468, 31, 0, 0, 0.03060996362), ('base', 3, 0.004178272981, 7.902877533102, (19.546105729371, 0.002960895366, 6.515368576457, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.199269712186, 0.005095277507, 1.000554185429, 6.74308999687, -0.001993805636, 31, 0, 0, 0.005095277507, 9.200617022906, 0.006442588228, 1.000700725038, 6.734185324556, -0.01089847795, 31, 0, 0, 0.006442588228), ('bool', 4, 0.005571030641, 7.487840033823, (42.735947727701, 0.00647375346, 10.683986931925, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.19806169848, 0.003887263802, 1.000422796395, 6.74377371374, -0.001310088766, 31, 0, 0, 0.003887263802, 9.17747145926, -0.016702975418, 0.99818330884, 6.732862933377, -0.012220869129, 31, 0, 0, -0.016702975418), ('c', 6, 0.008356545961, 6.902877533102, (56.655207403921, 0.008582279427, 9.44253456732, 0, 0.0, 6, 1.0), 0.039983649859, 0.008552038056, 9.200021800592, 0.005847365914, 1.000635985966, 6.744687273059, -0.000396529447, 31, 0, 0, 0.005847365914, 9.182221588748, -0.011952845931, 0.99869995441, 6.731647477201, -0.013436325305, 31, 0, 0, -0.011952845931), ('cand', 4, 0.005571030641, 7.487840033823, (23.540485331256, 0.003565974466, 5.885121332814, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.027033611108, -0.16714082357, 0.981821007992, 6.74377371374, -0.001310088766, 30, -1, -1, -0.16714082357, 9.030322146421, -0.163852288258, 0.982178683968, 6.732862933377, -0.012220869129, 30, -1, -1, -0.163852288258), ('candidates', 4, 0.005571030641, 7.487840033823, (23.720527773163, 0.003593247767, 5.930131943291, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.199838272812, 0.005663838134, 1.000616024655, 6.74377371374, -0.001310088766, 31, 0, 0, 0.005663838134, 9.204771586938, 0.01059715226, 1.001152594214, 6.732862933377, -0.012220869129, 31, 0, 0, 0.01059715226), ('check', 10, 0.013927576602, 6.165911938936, (58.392223182593, 0.008845407134, 5.839222318259, 0, 0.0, 10, 1.0), 0.059524853427, 0.012731674411, 9.201665875966, 0.007491441287, 1.000814803041, 6.745788837085, 0.000705034578, 31, 0, 0, 0.007491441287, 9.153722993307, -0.040451441372, 0.99560031826, 6.733029712319, -0.012054090187, 29, -2, -2, -0.040451441372), ('checks', 43, 0.059888579387, 4.061575279121, (181.213170638123, 0.02745064642, 4.214259782282, 0, 0.0, 43, 1.0), 0.168602488154, 0.03606211289, 9.201099062803, 0.006924628124, 1.000753153877, 6.748804313737, 0.003720511231, 31, 0, 0, 0.006924628124, 9.036277201844, -0.157897232834, 0.982826382732, 6.826936892481, 0.081853089975, 28, -3, -3, -0.157897232834), ('colour', 7, 0.009749303621, 6.680485111765, (53.011952246091, 0.008030389579, 7.573136035156, 0, 0.0, 7, 1.0), 0.045144729721, 0.009655933062, 9.198900460776, 0.004726026097, 1.000514023976, 6.745024197634, -5.9604872e-05, 31, 0, 0, 0.004726026097, 9.19474223718, 0.000567802502, 1.000061756768, 6.731585511038, -0.013498291468, 31, 0, 0, 0.000567802502), ('counts', 10, 0.013927576602, 6.165911938936, (66.756479052795, 0.010112446553, 6.67564790528, 0, 0.0, 10, 1.0), 0.059524853427, 0.012731674411, 9.200472660318, 0.006298225639, 1.00068502351, 6.745788837085, 0.000705034578, 31, 0, 0, 0.006298225639, 9.18314922975, -0.011025204928, 0.998800848841, 6.733029712319, -0.012054090187, 30, -1, -1, -0.011025204928), ('detail', 10, 0.013927576602, 6.165911938936, (73.616459337388, 0.01115161436, 7.361645933739, 1, 0.1, 9, 0.9), 0.059524853427, 0.012731674411, 9.197712979198, 0.003538544519, 1.000384868108, 6.745788837085, 0.000705034578, 31, 0, 0, 0.003538544519, 9.200922260401, 0.006747825723, 1.000733924048, 6.733029712319, -0.012054090187, 31, 0, 0, 0.006747825723), ('diffuse', 4, 0.005571030641, 7.487840033823, (36.373343461535, 0.005509929477, 9.093335865384, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.17336092016, -0.020813514518, 0.997736228014, 6.74377371374, -0.001310088766, 31, 0, 0, -0.020813514518, 9.158530029387, -0.035644405291, 0.996123153248, 6.732862933377, -0.012220869129, 31, 0, 0, -0.035644405291), ('exc', 4, 0.005571030641, 7.487840033823, (38.91850575039, 0.005895477336, 9.729626437598, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.19967261992, 0.005498185241, 1.000598007497, 6.74377371374, -0.001310088766, 31, 0, 0, 0.005498185241, 9.18311371722, -0.011060717459, 0.998796986338, 6.732862933377, -0.012220869129, 31, 0, 0, -0.011060717459), ('expected', 5, 0.006963788301, 7.165911938936, (47.197532141754, 0.00714960597, 9.439506428351, 0, 0.0, 5, 1.0), 0.03458935694, 0.007398261487, 9.198578249047, 0.004403814369, 1.000478978771, 6.74428212096, -0.000801681546, 31, 0, 0, 0.004403814369, 9.185055313886, -0.009119120793, 0.999008163174, 6.732050926176, -0.01303287633, 31, 0, 0, -0.009119120793), ('failed', 5, 0.006963788301, 7.165911938936, (54.381445859288, 0.008237844064, 10.876289171858, 0, 0.0, 5, 1.0), 0.03458935694, 0.007398261487, 9.199323585581, 0.005149150902, 1.000560044944, 6.74428212096, -0.000801681546, 31, 0, 0, 0.005149150902, 9.175152852032, -0.019021582647, 0.99793112663, 6.732050926176, -0.01303287633, 31, 0, 0, -0.019021582647), ('found', 3, 0.004178272981, 7.902877533102, (33.565876075069, 0.005084646953, 11.188625358356, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.19808330234, 0.003908867662, 1.000425146128, 6.74308999687, -0.001993805636, 31, 0, 0, 0.003908867662, 9.178112690929, -0.01606174375, 0.998253052097, 6.734185324556, -0.01089847795, 31, 0, 0, -0.01606174375), ('g', 6, 0.008356545961, 6.902877533102, (29.265177682889, 0.00443316588, 4.877529613815, 0, 0.0, 6, 1.0), 0.039983649859, 0.008552038056, 9.199530324399, 0.005355889721, 1.000582530793, 6.744687273059, -0.000396529447, 31, 0, 0, 0.005355889721, 9.217594442817, 0.023420008138, 1.002547266022, 6.731647477201, -0.013436325305, 31, 0, 0, 0.023420008138), ('get', 4, 0.005571030641, 7.487840033823, (37.018558809018, 0.00560766839, 9.254639702255, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.197791004207, 0.003616569528, 1.000393354461, 6.74377371374, -0.001310088766, 31, 0, 0, 0.003616569528, 9.181775046108, -0.012399388571, 0.998651386412, 6.732862933377, -0.012220869129, 31, 0, 0, -0.012399388571), ('group', 13, 0.018105849582, 5.787400315682, (80.067049472612, 0.012128766674, 6.159003805586, 1, 0.076923076923, 12, 0.923076923077), 0.072631981547, 0.015535136798, 9.19770597449, 0.003531539811, 1.000384106244, 6.746341431773, 0.001257629266, 31, 0, 0, 0.003531539811, 9.191564575168, -0.00260985951, 0.999716139874, 6.736382627783, -0.008701174723, 30, -1, -1, -0.00260985951), ('help', 5, 0.006963788301, 7.165911938936, (49.98812148157, 0.007572331763, 9.997624296314, 0, 0.0, 5, 1.0), 0.03458935694, 0.007398261487, 9.200357991009, 0.00618355633, 1.000672551557, 6.74428212096, -0.000801681546, 31, 0, 0, 0.00618355633, 9.177293472639, -0.01688096204, 0.99816395021, 6.732050926176, -0.01303287633, 31, 0, 0, -0.01688096204), ('hint', 5, 0.006963788301, 7.165911938936, (48.775754335193, 0.007388679208, 9.755150867039, 0, 0.0, 5, 1.0), 0.03458935694, 0.007398261487, 9.197979750193, 0.003805315515, 1.000413883328, 6.74428212096, -0.000801681546, 31, 0, 0, 0.003805315515, 9.178043789865, -0.016130644813, 0.998245558106, 6.732050926176, -0.01303287633, 31, 0, 0, -0.016130644813), ('is_file', 10, 0.013927576602, 6.165911938936, (64.027746876548, 0.009699091045, 6.402774687655, 0, 0.0, 10, 1.0), 0.059524853427, 0.012731674411, 9.200634708458, 0.006460273779, 1.000702648598, 6.745788837085, 0.000705034578, 31, 0, 0, 0.006460273779, 9.213134121408, 0.01895968673, 1.00206214129, 6.733029712319, -0.012054090187, 31, 0, 0, 0.01895968673), ('join', 3, 0.004178272981, 7.902877533102, (44.27913616395, 0.006707519693, 14.75971205465, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.197487537794, 0.003313103115, 1.000360348081, 6.74308999687, -0.001993805636, 31, 0, 0, 0.003313103115, 9.164863800502, -0.029310634177, 0.996812042845, 6.734185324556, -0.01089847795, 31, 0, 0, -0.029310634177), ('len', 4, 0.005571030641, 7.487840033823, (42.444161816175, 0.006429552965, 10.611040454044, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.197977137471, 0.003802702793, 1.000413599157, 6.74377371374, -0.001310088766, 31, 0, 0, 0.003802702793, 9.180027123849, -0.01414731083, 0.998461274481, 6.732862933377, -0.012220869129, 31, 0, 0, -0.01414731083), ('line', 3, 0.004178272981, 7.902877533102, (38.244984659564, 0.005793450595, 12.748328219855, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.199440227504, 0.005265792826, 1.000572731447, 6.74308999687, -0.001993805636, 31, 0, 0, 0.005265792826, 9.171280977233, -0.022893457446, 0.997510004013, 6.734185324556, -0.01089847795, 31, 0, 0, -0.022893457446), ('lines', 6, 0.008356545961, 6.902877533102, (51.845487987365, 0.007853690514, 8.640914664561, 0, 0.0, 6, 1.0), 0.039983649859, 0.008552038056, 9.199913643554, 0.005739208875, 1.000624222318, 6.744687273059, -0.000396529447, 31, 0, 0, 0.005739208875, 9.185751948758, -0.00842248592, 0.999083932333, 6.731647477201, -0.013436325305, 31, 0, 0, -0.00842248592), ('link', 7, 0.009749303621, 6.680485111765, (52.91093390681, 0.008015087056, 7.55870484383, 0, 0.0, 7, 1.0), 0.045144729721, 0.009655933062, 9.199630794271, 0.005456359593, 1.00059345835, 6.745024197634, -5.9604872e-05, 31, 0, 0, 0.005456359593, 9.194805345797, 0.000630911118, 1.000068620747, 6.731585511038, -0.013498291468, 31, 0, 0, 0.000630911118), ('list', 12, 0.016713091922, 5.902877533102, (86.094307245365, 0.013041791491, 7.17452560378, 0, 0.0, 12, 1.0), 0.068382667174, 0.014626257835, 9.198447467689, 0.004273033011, 1.000464754399, 6.746173559913, 0.001089757407, 31, 0, 0, 0.004273033011, 9.203967783127, 0.009793348449, 1.001065168876, 6.735083262681, -0.010000539825, 31, 0, 0, 0.009793348449), ('m', 3, 0.004178272981, 7.902877533102, (36.049134521447, 0.005460817456, 12.016378173816, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198807412235, 0.004632977556, 1.000503903596, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004632977556, 9.176827962051, -0.017346472627, 0.998113319173, 6.734185324556, -0.01089847795, 31, 0, 0, -0.017346472627), ('matched', 6, 0.008356545961, 6.902877533102, (50.264045124731, 0.007614129401, 8.377340854122, 0, 0.0, 6, 1.0), 0.039983649859, 0.008552038056, 9.198739305114, 0.004564870435, 1.000496495957, 6.744687273059, -0.000396529447, 31, 0, 0, 0.004564870435, 9.191035169181, -0.003139265497, 0.999658559285, 6.731647477201, -0.013436325305, 31, 0, 0, -0.003139265497), ('minimum', 3, 0.004178272981, 7.902877533102, (37.356892876082, 0.005658920122, 12.452297625361, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198228560016, 0.004054125338, 1.00044094501, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004054125338, 9.175359859057, -0.018814575622, 0.99795364165, 6.734185324556, -0.01089847795, 31, 0, 0, -0.018814575622), ('missing', 4, 0.005571030641, 7.487840033823, (39.617848292951, 0.006001415579, 9.904462073238, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.194289539725, 0.000115105047, 1.000012519346, 6.74377371374, -0.001310088766, 31, 0, 0, 0.000115105047, 9.17830307841, -0.015871356268, 0.998273759501, 6.732862933377, -0.012220869129, 31, 0, 0, -0.015871356268), ('model', 3, 0.004178272981, 7.902877533102, (30.895582542349, 0.004680143884, 10.298527514116, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198700479992, 0.004526045313, 1.000492273161, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004526045313, 9.18070913977, -0.013465294909, 0.998535453617, 6.734185324556, -0.01089847795, 31, 0, 0, -0.013465294909), ('name', 12, 0.016713091922, 5.902877533102, (78.752783949384, 0.011929678285, 6.562731995782, 1, 0.083333333333, 11, 0.916666666667), 0.068382667174, 0.014626257835, 9.1977134981, 0.003539063422, 1.000384924546, 6.746173559913, 0.001089757407, 31, 0, 0, 0.003539063422, 9.218141518635, 0.023967083957, 1.002606768463, 6.735083262681, -0.010000539825, 31, 0, 0, 0.023967083957), ('ok', 5, 0.006963788301, 7.165911938936, (34.637578557599, 0.005246991256, 6.92751571152, 0, 0.0, 5, 1.0), 0.03458935694, 0.007398261487, 9.198866511395, 0.004692076716, 1.000510331488, 6.74428212096, -0.000801681546, 31, 0, 0, 0.004692076716, 9.061381852135, -0.132792582543, 0.985556878055, 6.732050926176, -0.01303287633, 30, -1, -1, -0.132792582543), ('os', 3, 0.004178272981, 7.902877533102, (26.689554904811, 0.004043003785, 8.896518301604, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.199441428134, 0.005266993455, 1.000572862033, 6.74308999687, -0.001993805636, 31, 0, 0, 0.005266993455, 9.186522291358, -0.00765214332, 0.999167718279, 6.734185324556, -0.01089847795, 31, 0, 0, -0.00765214332), ('p', 4, 0.005571030641, 7.487840033823, (41.581049745133, 0.006298806485, 10.395262436283, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.198821210741, 0.004646776063, 1.000505404384, 6.74377371374, -0.001310088766, 31, 0, 0, 0.004646776063, 9.181836804626, -0.012337630053, 0.998658103548, 6.732862933377, -0.012220869129, 31, 0, 0, -0.012337630053), ('parser', 7, 0.009749303621, 6.680485111765, (55.735118888623, 0.008442902005, 7.962159841232, 0, 0.0, 7, 1.0), 0.045144729721, 0.009655933062, 9.199842818879, 0.0056683842, 1.000616519106, 6.745024197634, -5.9604872e-05, 31, 0, 0, 0.0056683842, 9.190030604586, -0.004143830092, 0.999549298295, 6.731585511038, -0.013498291468, 31, 0, 0, -0.004143830092), ('path', 10, 0.013927576602, 6.165911938936, (50.244008247552, 0.007611094162, 5.024400824755, 0, 0.0, 10, 1.0), 0.059524853427, 0.012731674411, 9.198078936099, 0.00390450142, 1.000424671236, 6.745788837085, 0.000705034578, 31, 0, 0, 0.00390450142, 9.229174184409, 0.03499974973, 1.003806731097, 6.733029712319, -0.012054090187, 31, 0, 0, 0.03499974973), ('plugin', 4, 0.005571030641, 7.487840033823, (26.230261066857, 0.00397342875, 6.557565266714, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.0242354826, -0.169938952078, 0.981516670878, 6.74377371374, -0.001310088766, 30, -1, -1, -0.169938952078, 9.02368302891, -0.170491405769, 0.981456583516, 6.732862933377, -0.012220869129, 30, -1, -1, -0.170491405769), ('print', 3, 0.004178272981, 7.902877533102, (46.302308985722, 0.007013995219, 15.434102995241, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198411660543, 0.004237225865, 1.000460859852, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004237225865, 9.164684357403, -0.029490077275, 0.996792525802, 6.734185324556, -0.01089847795, 31, 0, 0, -0.029490077275), ('proc', 8, 0.011142061281, 6.487840033823, (48.724356881936, 0.007380893387, 6.090544610242, 0, 0.0, 8, 1.0), 0.050106161865, 0.01071712574, 9.200401062689, 0.006226628011, 1.000677236228, 6.745312630125, 0.000228827618, 31, 0, 0, 0.006226628011, 9.089994968918, -0.10417946576, 0.988668970064, 6.731817504412, -0.013266298094, 30, -1, -1, -0.10417946576), ('r', 7, 0.009749303621, 6.680485111765, (32.385281416271, 0.004905807377, 4.626468773753, 0, 0.0, 7, 1.0), 0.045144729721, 0.009655933062, 9.199828964295, 0.005654529616, 1.000615012219, 6.745024197634, -5.9604872e-05, 31, 0, 0, 0.005654529616, 9.224132300132, 0.029957865454, 1.003258352957, 6.731585511038, -0.013498291468, 31, 0, 0, 0.029957865454), ('readme', 3, 0.004178272981, 7.902877533102, (34.141871444827, 0.005171900242, 11.380623814942, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.19843324132, 0.004258806642, 1.000463207074, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004258806642, 9.178491662866, -0.015682771813, 0.998294270799, 6.734185324556, -0.01089847795, 31, 0, 0, -0.015682771813), ('rel', 9, 0.012534818942, 6.317915032381, (40.838128117801, 0.006186266768, 4.537569790867, 0, 0.0, 9, 1.0), 0.054893043072, 0.011740984002, 9.201575028997, 0.007400594319, 1.000804922114, 6.745564805114, 0.000481002608, 31, 0, 0, 0.007400594319, 9.048134844877, -0.146039589802, 0.984116073625, 6.732308038576, -0.01277576393, 30, -1, -1, -0.146039589802), ('returncode', 4, 0.005571030641, 7.487840033823, (35.226120626178, 0.005336145152, 8.806530156545, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.198436804389, 0.00426236971, 1.00046359461, 6.74377371374, -0.001310088766, 31, 0, 0, 0.00426236971, 9.187479895427, -0.006694539251, 0.999271871629, 6.732862933377, -0.012220869129, 31, 0, 0, -0.006694539251), ('rgb', 8, 0.011142061281, 6.487840033823, (54.628536666711, 0.008275274028, 6.828567083339, 0, 0.0, 8, 1.0), 0.050106161865, 0.01071712574, 9.200176107953, 0.006001673275, 1.000652769133, 6.745312630125, 0.000228827618, 31, 0, 0, 0.006001673275, 9.1983097513, 0.004135316621, 1.000449775741, 6.731817504412, -0.013266298094, 31, 0, 0, 0.004135316621), ('root', 23, 0.032033426184, 4.964278077766, (127.45418066671, 0.019307093606, 5.541486115944, 0, 0.0, 23, 1.0), 0.110226229975, 0.023576109655, 9.200429512868, 0.00625507819, 1.000680330598, 6.74752450437, 0.002440701863, 31, 0, 0, 0.00625507819, 9.270880873902, 0.076706439223, 1.0083429393, 6.757046075386, 0.01196227288, 31, 0, 0, 0.076706439223), ('run', 4, 0.005571030641, 7.487840033823, (49.414407304306, 0.007485424035, 12.353601826076, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.198570549685, 0.004396115006, 1.000478141353, 6.74377371374, -0.001310088766, 31, 0, 0, 0.004396115006, 9.168431139285, -0.025743295393, 0.997200042747, 6.732862933377, -0.012220869129, 31, 0, 0, -0.025743295393), ('s', 6, 0.008356545961, 6.902877533102, (54.387922503351, 0.008238825163, 9.064653750558, 0, 0.0, 6, 1.0), 0.039983649859, 0.008552038056, 9.200751137495, 0.006576702816, 1.000715311947, 6.744687273059, -0.000396529447, 31, 0, 0, 0.006576702816, 9.182838347764, -0.011336086915, 0.99876703591, 6.731647477201, -0.013436325305, 31, 0, 0, -0.011336086915), ('shutil', 3, 0.004178272981, 7.902877533102, (27.29377798534, 0.004134533082, 9.097925995113, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198870601589, 0.00469616691, 1.000510776356, 6.74308999687, -0.001993805636, 31, 0, 0, 0.00469616691, 9.185649292313, -0.008525142366, 0.999072766954, 6.734185324556, -0.01089847795, 31, 0, 0, -0.008525142366), ('spec', 4, 0.005571030641, 7.487840033823, (27.410755390743, 0.004152253126, 6.852688847686, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.039606247807, -0.154568186871, 0.98318846483, 6.74377371374, -0.001310088766, 30, -1, -1, -0.154568186871, 9.036661131172, -0.157513303506, 0.982868140623, 6.732862933377, -0.012220869129, 30, -1, -1, -0.157513303506), ('st_size', 3, 0.004178272981, 7.902877533102, (23.432081923928, 0.003549553233, 7.810693974643, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198509079119, 0.00433464444, 1.000471455536, 6.74308999687, -0.001993805636, 31, 0, 0, 0.00433464444, 9.194566801072, 0.000392366393, 1.000042675544, 6.734185324556, -0.01089847795, 31, 0, 0, 0.000392366393), ('stat', 3, 0.004178272981, 7.902877533102, (23.543879388834, 0.003566488607, 7.847959796278, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198509079119, 0.00433464444, 1.000471455536, 6.74308999687, -0.001993805636, 31, 0, 0, 0.00433464444, 9.194566801072, 0.000392366393, 1.000042675544, 6.734185324556, -0.01089847795, 31, 0, 0, 0.000392366393), ('status', 5, 0.006963788301, 7.165911938936, (53.377088648927, 0.008085701399, 10.675417729785, 1, 0.2, 4, 0.8), 0.03458935694, 0.007398261487, 9.197705958741, 0.003531524062, 1.000384104531, 6.74428212096, -0.000801681546, 31, 0, 0, 0.003531524062, 9.174273148464, -0.019901286214, 0.997835446091, 6.732050926176, -0.01303287633, 31, 0, 0, -0.019901286214), ('str', 21, 0.029247910864, 5.095522611044, (122.779475363374, 0.018598956985, 5.84664168397, 4, 0.190476190476, 17, 0.809523809524), 0.103302074872, 0.022095113344, 9.200988279534, 0.006813844856, 1.000741104588, 6.747337160717, 0.002253358211, 31, 0, 0, 0.006813844856, 8.955553558461, -0.238620876217, 0.974046514136, 6.751958449588, 0.006874647082, 29, -2, -2, -0.238620876217), ('strict', 4, 0.005571030641, 7.487840033823, (51.171928545983, 0.007751657963, 12.792982136496, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.198751807595, 0.004577372916, 1.000497855783, 6.74377371374, -0.001310088766, 31, 0, 0, 0.004577372916, 9.168466032693, -0.025708401985, 0.997203837912, 6.732862933377, -0.012220869129, 31, 0, 0, -0.025708401985), ('subprocess', 4, 0.005571030641, 7.487840033823, (33.420067268499, 0.005062559452, 8.355016817125, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.199724242229, 0.005549807551, 1.000603622173, 6.74377371374, -0.001310088766, 31, 0, 0, 0.005549807551, 9.190691999766, -0.003482434913, 0.999621234627, 6.732862933377, -0.012220869129, 31, 0, 0, -0.003482434913), ('tail', 3, 0.004178272981, 7.902877533102, (29.891925208164, 0.004528107239, 9.963975069388, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.199086647853, 0.004912213175, 1.000534274525, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004912213175, 9.18468106071, -0.009493373968, 0.998967457705, 6.734185324556, -0.01089847795, 31, 0, 0, -0.009493373968), ('text', 5, 0.006963788301, 7.165911938936, (44.431739503488, 0.006730636447, 8.886347900698, 0, 0.0, 5, 1.0), 0.03458935694, 0.007398261487, 9.197892765729, 0.00371833105, 1.000404422504, 6.74428212096, -0.000801681546, 31, 0, 0, 0.00371833105, 9.187038838818, -0.007135595861, 0.999223900317, 6.732050926176, -0.01303287633, 31, 0, 0, -0.007135595861), ('tool', 4, 0.005571030641, 7.487840033823, (28.301069318312, 0.004287120216, 7.075267329578, 0, 0.0, 4, 1.0), 0.028914625114, 0.006184502296, 9.048679341416, -0.145495093262, 0.984175295531, 6.74377371374, -0.001310088766, 30, -1, -1, -0.145495093262, 9.04160588379, -0.152568550888, 0.983405954284, 6.732862933377, -0.012220869129, 30, -1, -1, -0.152568550888), ('tuple', 3, 0.004178272981, 7.902877533102, (34.119267165043, 0.005168476087, 11.373089055014, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198450152881, 0.004275718202, 1.000465046452, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004275718202, 9.177378384295, -0.016796050384, 0.998173185586, 6.734185324556, -0.01089847795, 31, 0, 0, -0.016796050384), ('validator', 3, 0.004178272981, 7.902877533102, (29.403889831024, 0.00445417836, 9.801296610341, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198866511395, 0.004692076716, 1.000510331488, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004692076716, 9.185402803199, -0.00877163148, 0.999045957683, 6.734185324556, -0.01089847795, 31, 0, 0, -0.00877163148), ('visual', 3, 0.004178272981, 7.902877533102, (32.781037458212, 0.004965757541, 10.927012486071, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198700479992, 0.004526045313, 1.000492273161, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004526045313, 9.179013770068, -0.01516066461, 0.99835105754, 6.734185324556, -0.01089847795, 31, 0, 0, -0.01516066461), ('visuals', 3, 0.004178272981, 7.902877533102, (35.30613460862, 0.00534826588, 11.768711536207, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198471113289, 0.004296678611, 1.000467326201, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004296678611, 9.177204352611, -0.016970082068, 0.998154257113, 6.734185324556, -0.01089847795, 31, 0, 0, -0.016970082068), ('w', 3, 0.004178272981, 7.902877533102, (34.737120023592, 0.005262070058, 11.579040007864, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.19843324132, 0.004258806642, 1.000463207074, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004258806642, 9.178491662866, -0.015682771813, 0.998294270799, 6.734185324556, -0.01089847795, 31, 0, 0, -0.015682771813), ('which', 3, 0.004178272981, 7.902877533102, (27.114597154253, 0.0041073903, 9.038199051418, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198870601589, 0.00469616691, 1.000510776356, 6.74308999687, -0.001993805636, 31, 0, 0, 0.00469616691, 9.185649292313, -0.008525142366, 0.999072766954, 6.734185324556, -0.01089847795, 31, 0, 0, -0.008525142366), ('world', 8, 0.011142061281, 6.487840033823, (55.309249196257, 0.008378390147, 6.913656149532, 0, 0.0, 8, 1.0), 0.050106161865, 0.01071712574, 9.200258636172, 0.006084201494, 1.000661745275, 6.745312630125, 0.000228827618, 31, 0, 0, 0.006084201494, 9.201979577724, 0.007805143045, 1.000848922663, 6.731817504412, -0.013266298094, 31, 0, 0, 0.007805143045), ('wrong', 3, 0.004178272981, 7.902877533102, (36.585613597873, 0.005542084714, 12.195204532624, 0, 0.0, 3, 1.0), 0.022887983066, 0.004895473597, 9.198807412235, 0.004632977556, 1.000503903596, 6.74308999687, -0.001993805636, 31, 0, 0, 0.004632977556, 9.175674085278, -0.018500349401, 0.997987818316, 6.734185324556, -0.01089847795, 31, 0, 0, -0.018500349401)], (83, (-0.022533023738, -0.012337630053, -0.238620876217, 0.082525675832), (-0.003382420014, 0.004632977556, -0.169938952078, 0.007491441287)), ((10, 36, 14, 10, 13, 0), (['Path', 'cand', 'checks', 'ok', 'plugin', 'proc', 'rel', 'spec', 'str', 'tool'], ['Optional', 'action', 'add_argument', 'allow_unbuilt', 'argv', 'attrib', 'bool', 'c', 'check', 'counts', 'diffuse', 'exc', 'failed', 'found', 'get', 'help', 'hint', 'join', 'len', 'line', 'm', 'minimum', 'missing', 'model', 'p', 'print', 'readme', 'run', 's', 'status', 'strict', 'tuple', 'visual', 'visuals', 'w', 'wrong'], ['args', 'expected', 'group', 'lines', 'matched', 'os', 'parser', 'returncode', 'shutil', 'subprocess', 'tail', 'text', 'validator', 'which'], ['arg', 'base', 'colour', 'detail', 'link', 'list', 'rgb', 'st_size', 'stat', 'world'], ['Check', 'FAIL', 'PASS', 'WARN', 'append', 'b', 'candidates', 'g', 'is_file', 'name', 'path', 'r', 'root'], []), [('checks', 43, 4.061575279121, 4.214259782282, -0.157897232834, 0.006924628124), ('Check', 33, 4.443445914465, 4.479781660391, 0.034691077921, 0.003669860359), ('root', 23, 4.964278077766, 5.541486115944, 0.076706439223, 0.00625507819), ('append', 22, 5.028408415186, 5.066498466782, 0.082525675832, 0.005798211155), ('str', 21, 5.095522611044, 5.84664168397, -0.238620876217, 0.006813844856), ('FAIL', 19, 5.239912520379, 6.00641781508, 0.04736343197, 0.003585357719), ('WARN', 14, 5.680485111765, 6.724361063439, 0.02178384147, 0.003556272052), ('PASS', 13, 5.787400315682, 7.16715595096, 0.01343442238, 0.003607694343), ('group', 13, 5.787400315682, 6.159003805586, -0.00260985951, 0.003531539811), ('Path', 12, 5.902877533102, 6.233825870909, -0.156809524145, 0.003695779596)], [('Optional', 3, 7.902877533102, 14.450361292081, -0.028428453999, 0.005095277507), ('arg', 3, 7.902877533102, 6.310628770996, 0.006442588228, 0.005095277507), ('argv', 3, 7.902877533102, 14.631494389232, -0.028265742294, 0.005182932844), ('attrib', 3, 7.902877533102, 10.954719544081, -0.01601398356, 0.003947197572), ('base', 3, 7.902877533102, 6.515368576457, 0.006442588228, 0.005095277507), ('found', 3, 7.902877533102, 11.188625358356, -0.01606174375, 0.003908867662), ('join', 3, 7.902877533102, 14.75971205465, -0.029310634177, 0.003313103115), ('line', 3, 7.902877533102, 12.748328219855, -0.022893457446, 0.005265792826), ('m', 3, 7.902877533102, 12.016378173816, -0.017346472627, 0.004632977556), ('minimum', 3, 7.902877533102, 12.452297625361, -0.018814575622, 0.004054125338)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-dmc inventory")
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
