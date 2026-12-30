import ast,collections,math,os,unittest
# Distinct case-sensitively; tANS/FSE state-table profile.
# End-state variants use L+L//2 and 2L-1 at primary L=4096; 2R charge = 24.
# Dis-merged variant pinned literally as f_i<2 merged, as stated.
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
 def rans(seq,M=None,alloc="primary",alpha_order="asc",forward=False,L=1<<23,flush=4):
  seq=list(seq); n=len(seq); fr=collections.Counter(seq); Vseq=len(fr)
  if M is None: M=4096 if Vseq<=4096 else 1<<math.ceil(math.log2(2*Vseq))
  while M<Vseq: M*=2
  Mbits=int(math.log2(M))
  if alloc=="primary":
   R=M-Vseq; q={v:1 for v in fr}
   raw={v:R*fr[v]/n if n else 0.0 for v in fr}
   for v in fr: q[v]+=int(math.floor(raw[v]))
   rem=M-sum(q.values())
   order=sorted(fr,key=lambda v:(-(raw[v]-math.floor(raw[v])),-fr[v],v))
   for v in order[:rem]: q[v]+=1
  else:
   raw={v:M*fr[v]/n if n else 0.0 for v in fr}
   q={v:max(1,int(math.floor(raw[v]))) for v in fr}
   while sum(q.values())>M:
    v=max((u for u in fr if q[u]>1),key=lambda u:(q[u],u))
    q[v]-=1
   order=sorted(fr,key=lambda v:(-(raw[v]-math.floor(raw[v])),-fr[v],v))
   i=0
   while sum(q.values())<M:
    q[order[i%len(order)]]+=1; i+=1
  if alpha_order=="asc": alpha=sorted(fr)
  else: alpha=sorted(fr,key=lambda v:(-fr[v],v))
  C={}; acc=0
  for v in alpha: C[v]=acc; acc+=q[v]
  cross=-sum((fr[v]/n)*math.log2(q[v]/M) for v in fr) if n else 0.0
  state=L; emitted=[]; recs=[]
  idxs=range(n) if forward else range(n-1,-1,-1)
  for idx in idxs:
   tok=seq[idx]; qq=q[tok]; before=state; nb=0
   xmax=((L>>Mbits)<<8)*qq
   while state>=xmax:
    emitted.append(state&255); state>>=8; nb+=1
   state=((state//qq)<<Mbits)+(state%qq)+C[tok]
   recs.append((idx+1,tok,qq,C[tok],before,nb,state))
  E=len(emitted)
  if flush is None: B=8*E+math.log2(state) if state>0 else 8*E
  else: B=8*(E+flush)
  # decode
  slot_sym=[None]*M
  for v in alpha:
   for sl in range(C[v],C[v]+q[v]): slot_sym[sl]=v
  stack=list(reversed(emitted)); xstate=state; decoded=[]; consumed=0
  for _ in range(n):
   slot=xstate&(M-1); sym=slot_sym[slot]; decoded.append(sym)
   xstate=q[sym]*(xstate>>Mbits)+(slot-C[sym])
   while xstate<L and stack:
    xstate=(xstate<<8)|stack.pop(); consumed+=1
  expect=list(seq) if not forward else list(reversed(seq))
  return (cross,B,E,state,q,C,alpha,recs,decoded==expect,xstate,consumed,M)
 cross0,Brans0,E0,xfin0,q0,C0,alpha0,rrecs0,dec_ok0,dec_state0,dec_cons0,M0=rans(x)
 def tans(seq,L=None,alloc="primary",alpha_order="asc",forward=False,mult=2654435761,bitrev=False,end_off=0,charge=None):
  seq=list(seq); n=len(seq); fr=collections.Counter(seq); Vseq=len(fr)
  if L is None: L=4096 if Vseq<=4096 else 1<<math.ceil(math.log2(2*Vseq))
  while L<Vseq: L*=2
  R=int(math.log2(L))
  if alloc=="primary":
   Rr=L-Vseq; q={v:1 for v in fr}
   raw={v:Rr*fr[v]/n if n else 0.0 for v in fr}
   for v in fr: q[v]+=int(math.floor(raw[v]))
   rem=L-sum(q.values())
   order=sorted(fr,key=lambda v:(-(raw[v]-math.floor(raw[v])),-fr[v],v))
   for v in order[:rem]: q[v]+=1
  else:
   raw={v:L*fr[v]/n if n else 0.0 for v in fr}
   q={v:max(1,int(math.floor(raw[v]))) for v in fr}
   while sum(q.values())>L:
    v=max((u for u in fr if q[u]>1),key=lambda u:(q[u],u)); q[v]-=1
   order=sorted(fr,key=lambda v:(-(raw[v]-math.floor(raw[v])),-fr[v],v)); i=0
   while sum(q.values())<L:
    q[order[i%len(order)]]+=1; i+=1
  alpha=sorted(fr) if alpha_order=="asc" else sorted(fr,key=lambda v:(-fr[v],v))
  C={}; acc=0
  for v in alpha: C[v]=acc; acc+=q[v]
  rank_sym=[None]*L
  for v in alpha:
   for r in range(C[v],C[v]+q[v]): rank_sym[r]=v
  slots=[]
  for sl in range(L):
   if bitrev: r=int(format(sl,"0%db"%R)[::-1],2) if R else 0
   else: r=(sl*mult)%L
   slots.append(rank_sym[r])
  # decode table per slot
  seen=collections.Counter(); slot_j=[0]*L; slot_nb=[0]*L; slot_t=[0]*L
  sym_slots={v:[] for v in alpha}
  for sl,a in enumerate(slots):
   j=seen[a]; seen[a]+=1; slot_j[sl]=j; sym_slots[a].append(sl)
   t=q[a]+j; slot_t[sl]=t
   slot_nb[sl]=R-(t.bit_length()-1)
  # encode intervals per symbol sorted by start
  intervals={}
  for a in alpha:
   iv=[]
   for j,sl in enumerate(sym_slots[a]):
    t=q[a]+j; nb=R-(t.bit_length()-1)
    iv.append((t<<nb,(t+1)<<nb,j,sl,nb,t))
   iv.sort(); intervals[a]=iv
  cross=-sum((fr[v]/n)*math.log2(q[v]/L) for v in fr) if n else 0.0
  cur=L+end_off; stack=[]; recs=[]; emit_by_pos=[0]*n
  idxs=range(n) if forward else range(n-1,-1,-1)
  import bisect as _bisect
  starts={a:[iv[0] for iv in intervals[a]] for a in alpha}
  for idx in idxs:
   a=seq[idx]; ivs=intervals[a]
   k=_bisect.bisect_right(starts[a],cur)-1
   lo,hi,j,sl,nb,t=ivs[k]
   val=cur-lo; stack.append((nb,val)); emit_by_pos[idx]=nb
   before=cur; cur=L+sl
   recs.append((idx+1,a,q[a],j,sl,nb,val,before,cur))
  E=sum(nb for nb,_ in stack)
  B=(R if charge is None else charge)+E
  # decode
  state=cur; decoded=[]; visits=[]; consumed=0
  pop=list(stack)
  for _ in range(n):
   visits.append(state)
   sl=state-L; a=slots[sl]; decoded.append(a)
   nb=slot_nb[sl]; t=slot_t[sl]
   v=pop.pop()[1] if pop else 0; consumed+=nb
   state=(t<<nb)+v
  expect=list(seq) if not forward else list(reversed(seq))
  ok=(decoded==expect and state==L+end_off and consumed==E)
  return (cross,B,E,cur,q,C,alpha,recs,ok,state,consumed,L,slots,slot_nb,visits,emit_by_pos)
 crossT,Btans0,Et0,init0,qt0,Ct0,alphaT,trecs0,tdec_ok,tdec_state,tdec_cons,L0,slots0,slot_nb0,visits0,emit_pos0=tans(x)
 base=Btans0/N if N else 0.0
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
 def stats(vals):
  if not vals: return (0.0,0.0,0.0,0,0)
  muv=sum(vals)/len(vals)
  return tuple(r12(v) for v in (muv,med7(sorted(vals)),
   math.sqrt(sum((v-muv)**2 for v in vals)/len(vals)),min(vals),max(vals)))
 ideal=[-math.log2(qt0[t]/L0) for t in x]
 sb=sorted(ideal)
 def q7of(vals,q):
  sv=sorted(vals)
  if not sv: return 0.0
  h=(len(sv)-1)*q; lo=int(math.floor(h)); hi=min(lo+1,len(sv)-1)
  return sv[lo]+(h-lo)*(sv[hi]-sv[lo])
 deciles=[r12(q7of(emit_pos0,q/10)) for q in range(1,10)]
 errs={v:abs(qt0[v]/L0-ps[v]) for v in freq}
 rel={v:errs[v]/ps[v] if ps[v] else 0.0 for v in freq}
 max_abs_id=max(errs,key=lambda v:(errs[v],v)) if errs else None
 max_rel_id=max(rel,key=lambda v:(rel[v],v)) if rel else None
 Hq=-sum((qt0[v]/L0)*math.log2(qt0[v]/L0) for v in freq)
 kl_pq=sum(ps[v]*math.log2(ps[v]/(qt0[v]/L0)) for v in freq)
 kl_qp=sum((qt0[v]/L0)*math.log2((qt0[v]/L0)/ps[v]) for v in freq)
 js=0.5*sum(ps[v]*math.log2(ps[v]/((ps[v]+qt0[v]/L0)/2)) for v in freq)+0.5*sum((qt0[v]/L0)*math.log2((qt0[v]/L0)/((ps[v]+qt0[v]/L0)/2)) for v in freq)
 runs=[]; 
 for a in slots0:
  if runs and runs[-1][0]==a: runs[-1][1]+=1
  else: runs.append([a,1])
 adj=sum(1 for i in range(L0-1) if slots0[i]==slots0[i+1])
 slot_counts=collections.Counter(slots0)
 visit_counts=collections.Counter(visits0)
 vent=-sum((c/N)*math.log2(c/N) for c in visit_counts.values()) if N else 0.0
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  L0,int(math.log2(L0)),crossT,crossT-Hbits,crossT/Hbits if Hbits else 0.0,
  Hbits/crossT if crossT else 0.0,Hq,
  sum(errs.values()),math.sqrt(sum(e*e for e in errs.values())),
  kl_pq,kl_qp,js,errs[max_abs_id] if max_abs_id else 0.0,
  rel[max_rel_id] if max_rel_id else 0.0,
  sum(1 for v in freq if qt0[v]==1),
  init0,L0,Et0,Btans0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Et0/N if N else 0.0,
  len(runs),max((r[1] for r in runs),default=0),
  L0/len(runs) if runs else 0.0,adj,adj/(L0-1) if L0>1 else 0.0,
  len(visit_counts),max(visit_counts.values()) if visit_counts else 0,
  sum(1 for c in visit_counts.values() if c==1),vent,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N,
  Bdmc0/N if N else 0.0,len(states0),Brans0/N if N else 0.0,E0))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0,Bppm0,Bctw0,Brep0,Bdmc0,Brans0)
 comp_rows=[tuple(r12(v) for v in (Btans0-Tx,Btans0/Tx if Tx else 0.0,Tx-Btans0)) for Tx in totals]
 ranked_q=sorted(freq,key=lambda v:(-freq[v],v))
 def sym_nb(v):
  vals=[slot_nb0[sl] for sl in range(L0) if slots0[sl]==v]
  return (min(vals),max(vals),r12(sum(vals)/len(vals))) if vals else (0,0,0.0)
 def gaps(v):
  pos=[sl for sl in range(L0) if slots0[sl]==v]
  g=[pos[i+1]-pos[i] for i in range(len(pos)-1)]
  return (r12(sum(g)/len(g)) if g else 0.0,min(g) if g else 0,max(g) if g else 0)
 nb_dist=sorted(collections.Counter(slot_nb0).items())
 w_p=sum((ps[slots0[sl]]/qt0[slots0[sl]])*slot_nb0[sl] for sl in range(L0))
 w_f=sum(freq[x[i]]*emit_pos0[i] for i in range(N))/sum(freq[x[i]] for i in range(N)) if N else 0.0
 dist=(stats(emit_pos0),deciles,
  sorted(collections.Counter(emit_pos0).items()),
  [(v,freq[v],qt0[v],r12(qt0[v]/L0),r12(ps[v]),sym_nb(v)) for v in ranked_q[:10]],
  [(v,freq[v],qt0[v],r12(qt0[v]/L0),r12(ps[v]),sym_nb(v)) for v in sorted(freq,key=lambda v:(freq[v],v))[:10]],
  max_abs_id,max_rel_id,tdec_ok,tdec_state,tdec_cons,
  [(sl,(sl*2654435761)%L0,slots0[sl]) for sl in range(10)],
  [(sl,(sl*2654435761)%L0,slots0[sl]) for sl in range(L0-10,L0)],
  all(slot_counts[v]==qt0[v] for v in freq),
  [(nb,c,r12(c/L0)) for nb,c in nb_dist],stats(slot_nb0),
  r12(w_p),r12(w_f),
  [(v,gaps(v)) for v in ranked_q[:10]],
  sorted([st for st,c in visit_counts.items() if c==max(visit_counts.values())])[:10] if visit_counts else [])
 cw_top=(trecs0[:10],trecs0[-10:])
 cw_bot=()
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  cum=sum(ideal[:k])
  row=[k,cum,cum/k if k else 0.0,sum(emit_pos0[:k])]
  row+=[cum/k-prev,(cum/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cum/k
 merges=pref
 def var_row(seq,**kw):
  out=tans(seq,**kw)
  cr2,B2,E2,init2=out[0],out[1],out[2],out[3]
  n=len(seq)
  return tuple(r12(v) for v in (cr2,B2/n if n else 0.0,E2,init2,out[11],
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,L=256),var_row(x,L=1024),var_row(x,L=16384),
  var_row(x,L=65536),var_row(x,alloc="pure"),
  var_row(x,mult=1),var_row(x,mult=1531),var_row(x,mult=40503),
  var_row(x,bitrev=True),
  var_row(x,alpha_order="freq"),var_row(x,forward=True),
  var_row(x,end_off=2048),var_row(x,end_off=4095),
  var_row(x,charge=0),var_row(x,charge=24),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Btans0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Btans0/(2*N) if N else 0.0))]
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
  out=tans(seq2); cr2,B2,E2=out[0],out[1],out[2]
  n2=len(seq2)
  sens.append(tuple(r12(v) for v in (B2/n2 if n2 else 0.0,
   (B2/n2-base) if n2 else 0.0,(B2/n2)/base if n2 and base else 0.0,
   cr2,E2)))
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
 ent_comps=[(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
  ib=sum(ideal[i] for i in range(N) if x[i] in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib/sum(ideal) if ideal else 0.0)),r12(ib/(k*obs)) if obs else 0.0,r12(sum(qt0[v] for v in ids_k)/len(ids_k)) if ids_k else 0.0,r12(sum(emit_pos0[i] for i in range(N) if x[i] in ids_k)/(k*obs)) if obs else 0.0))
  _cum_cov[0]+=ib/sum(ideal) if ideal else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(ideal[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib_g/sum(ideal) if ideal else 0.0)),r12(ib_g/gttok) if gttok else 0.0,r12(sum(qt0[v] for v in ids_g)/len(ids_g)) if ids_g else 0.0,r12(sum(emit_pos0[i] for i in range(N) if x[i] in ids_g)/gttok) if gttok else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   out=tans(seq2); cr2,B2,E2=out[0],out[1],out[2]
   return Hb2,B2/N2 if N2 else 0.0,cr2,E2,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(qt0[v],r12(-math.log2(qt0[v]/L0)),r12(f*(-math.log2(qt0[v]/L0))),r12(f*(-math.log2(qt0[v]/L0))/sum(ideal)) if ideal else 0.0,sum(emit_pos0[i] for i in range(N) if x[i]==v),r12(sum(emit_pos0[i] for i in range(N) if x[i]==v)/f)),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-crossT),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-crossT),r12(At),r12(Rt)))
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
  [(e[0],e[1],_dmap[e[0]][3],_dmap[e[0]][4][0],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(e[0],e[1],_dmap[e[0]][3],_dmap[e[0]][4][0],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 4096, 12, 6.064193604345, 0.000307832621, 1.000050764911, 0.999949237666, 6.087502113263, 0.016338219803, 0.002580912025, 0.000307832621, 0.000310136106, 7.72421e-05, 0.001374319698, 0.04296875, 0, 6551, 4096, 2158, 2170, 6.095505617978, 0.031619846254, 1.005214452819, 0.994812596651, 6.061797752809, 4096, 1, 1.0, 0, 0.0, 340, 3, 325, 8.383725320005, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14, 6.134831460674, 269), [(-322, 0.870786516854, 322), (-678, 0.761938202247, 678), (-6.0, 0.997242647059, 6.0), (11.256665266521, 1.005214452819, -11.256665266521), (9.256665266521, 1.004284018892, -9.256665266521), (-650, 0.769503546099, 650), (33.198425932584, 1.015536503874, -33.198425932584), (-201.530094313088, 0.91502106813, 201.530094313088), (-66.674056797218, 0.970190535096, 66.674056797218), (-438, 0.832055214724, 438), (-425.102569979442, 0.836190455477, 425.102569979442), (-14, 0.99358974359, 14)], ((6.061797752809, 6.0, 1.328850615794, 4, 9), [4.0, 5.0, 5.0, 6.0, 6.0, 6.0, 7.0, 7.0, 8.0], [(4, 51), (5, 78), (6, 87), (7, 89), (8, 40), (9, 11)], [('errors', 23, 259, 0.063232421875, 0.064606741573, (3, 4, 3.976833976834)), ('append', 16, 181, 0.044189453125, 0.044943820225, (4, 5, 4.414364640884)), ('rel', 16, 181, 0.044189453125, 0.044943820225, (4, 5, 4.414364640884)), ('root', 15, 169, 0.041259765625, 0.042134831461, (4, 5, 4.514792899408)), ('str', 13, 147, 0.035888671875, 0.036516853933, (4, 5, 4.741496598639)), ('warnings', 13, 147, 0.035888671875, 0.036516853933, (4, 5, 4.741496598639)), ('REQUIRED', 11, 125, 0.030517578125, 0.030898876404, (5, 6, 5.024)), ('ok', 9, 102, 0.02490234375, 0.025280898876, (5, 6, 5.254901960784)), ('sorted', 9, 102, 0.02490234375, 0.025280898876, (5, 6, 5.254901960784)), ('Path', 8, 91, 0.022216796875, 0.022471910112, (5, 6, 5.406593406593))], [('ArgumentParser', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('JSONDecodeError', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('OSError', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('TemporaryDirectory', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('__doc__', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('__file__', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('__name__', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('action', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('any', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333)), ('argparse', 1, 12, 0.0029296875, 0.002808988764, (8, 9, 8.333333333333))], 'errors', 'write_text', True, 4096, 2158, [(0, 0, 'ArgumentParser'), (1, 2481, 'rcl_hits'), (2, 866, 'base'), (3, 3347, 'shutil'), (4, 1732, 'list'), (5, 117, 'JSONDecodeError'), (6, 2598, 'read'), (7, 983, 'check'), (8, 3464, 'startswith'), (9, 1849, 'main')], [(4086, 3862, 'unlink'), (4087, 2247, 'parts'), (4088, 632, 'append'), (4089, 3113, 'run_sh'), (4090, 1498, 'exit'), (4091, 3979, 'warnings'), (4092, 2364, 'plugin'), (4093, 749, 'args'), (4094, 3230, 'sdf'), (4095, 1615, 'findall')], True, [(3, 6, 0.00146484375), (4, 623, 0.152099609375), (5, 909, 0.221923828125), (6, 999, 0.243896484375), (7, 979, 0.239013671875), (8, 452, 0.1103515625), (9, 128, 0.03125)], (6.02294921875, 6.0, 1.343372291887, 3, 9), 5.99977872571, 5.111923920995, [('errors', (15.767441860465, 5, 33)), ('append', (22.572222222222, 5, 33)), ('rel', (22.572222222222, 5, 33)), ('root', (24.184523809524, 5, 33)), ('str', (27.794520547945, 5, 38)), ('warnings', (27.828767123288, 5, 38)), ('REQUIRED', (32.766129032258, 5, 38)), ('ok', (40.227722772277, 33, 71)), ('sorted', (39.851485148515, 33, 71)), ('Path', (44.722222222222, 33, 71))], [4414]), ([(356, 'main', 57, 7, 501, 6, 0, 4096, 4597), (355, 'sys', 12, 5, 2993, 8, 245, 4597, 7089), (354, 'exit', 12, 1, 344, 9, 433, 7089, 4440), (353, '__name__', 12, 5, 2016, 8, 88, 4440, 6112), (352, 'print', 80, 15, 909, 6, 32, 6112, 5005), (351, 'error', 24, 15, 2642, 7, 13, 5005, 6738), (350, 'print', 80, 25, 1467, 6, 18, 6738, 5563), (349, 'errors', 259, 88, 1417, 4, 11, 5563, 5513), (348, 'error', 24, 19, 3342, 7, 9, 5513, 7438), (347, 'errors', 259, 205, 3243, 4, 14, 7438, 7339)], [(10, 'rel', 181, 110, 2537, 4, 11, 4667, 6633), (9, 'Path', 91, 12, 639, 6, 41, 6633, 4735), (8, 'root', 169, 126, 3034, 4, 15, 4735, 7130), (7, 'read', 68, 43, 2527, 6, 26, 7130, 6623), (6, 'REQUIRED', 125, 81, 2673, 5, 31, 6623, 6769), (5, 'ROS2_ARTIFACT_SUFFIXES', 24, 2, 507, 8, 113, 6769, 4603), (4, 'ROS2_ARTIFACT_NAMES', 24, 11, 2011, 7, 123, 4603, 6107), (3, 'EXPECTED_SUBSCRIBE', 46, 1, 109, 7, 91, 6107, 4205), (2, 'EXPECTED_PUBLISH', 57, 8, 596, 6, 45, 4205, 4692), (1, 'EXPECTED_SUBSCRIBE', 46, 27, 2455, 6, 20, 4692, 6551)]), (), (), (), [(1, 6.476438043943, 6.476438043943, 6, 0.0, 0.0), (2, 12.643548029778, 6.321774014889, 12, -0.154664029054, 0.976118967246), (4, 26.535023573, 6.63375589325, 26, 0.311981878361, 1.049350368682), (8, 49.495934510084, 6.186991813761, 49, -0.446764079489, 0.93265292141), (16, 92.473978452098, 5.779623653256, 92, -0.407368160504, 0.934157313802), (32, 175.389315839208, 5.480916119975, 175, -0.298707533281, 0.948317130803), (64, 354.443971355732, 5.538187052433, 354, 0.057270932458, 1.010449153245), (128, 741.888028497601, 5.796000222638, 742, 0.257813170204, 1.046551907287), (256, 1505.844109746141, 5.882203553696, 1505, 0.086203331058, 1.014872899887), (356, 2158.852923146649, 6.064193604345, 2158, 0.181990050649, 1.030939094336)], [(6.146599759859, 6.188202247191, 2195, 486, 256, 0.092696629213, 1.015207373272), (6.072668566522, 6.10393258427, 2163, 1419, 1024, 0.008426966292, 1.001382488479), (6.063921758987, 6.101123595506, 2158, 27391, 16384, 0.005617977528, 1.000921658986), (6.063888233569, 6.106741573034, 2158, 111451, 65536, 0.011235955056, 1.001843317972), (6.064037507409, 6.095505617978, 2158, 7880, 4096, 0.0, 1.0), (6.064193604345, 6.140449438202, 2174, 4183, 4096, 0.044943820225, 1.007373271889), (6.064193604345, 6.095505617978, 2158, 6025, 4096, 0.0, 1.0), (6.064193604345, 6.098314606742, 2159, 4284, 4096, 0.002808988764, 1.000460829493), (6.064193604345, 6.098314606742, 2159, 5344, 4096, 0.002808988764, 1.000460829493), (6.064193604345, 6.098314606742, 2159, 6258, 4096, 0.002808988764, 1.000460829493), (6.064193604345, 6.098314606742, 2159, 5155, 4096, 0.002808988764, 1.000460829493), (6.064193604345, 6.095505617978, 2158, 6551, 4096, 0.0, 1.0), (6.064193604345, 6.098314606742, 2159, 6551, 4096, 0.002808988764, 1.000460829493), (6.064193604345, 6.061797752809, 2158, 6551, 4096, -0.033707865169, 0.994470046083), (6.064193604345, 6.129213483146, 2158, 6551, 4096, 0.033707865169, 1.005529953917), (6.064193604345, 6.098314606742, 2159, 5155, 4096, 0.002808988764, 1.000460829493), (5.614671504241, 5.64606741573, 1998, 6391, 4096, -0.449438202247, 0.926267281106), (5.689922086162, 5.722222222222, 1842, 7776, 4096, -0.373283395755, 0.938760880696), (5.614671504241, 5.64606741573, 1998, 6391, 4096, -0.449438202247, 0.926267281106), (4.104818795895, 4.143258426966, 1463, 5028, 4096, -1.952247191011, 0.679723502304), (5.586822993093, 5.61797752809, 1988, 4458, 4096, -0.477528089888, 0.921658986175), (6.063169895147, 6.092696629213, 2157, 5833, 4096, -0.002808988764, 0.999539170507)], 0.5979897507806657, [], [(6.106442577031, 0.010936959053, 1.001794266094, 6.074971619457, 2168), (6.09014084507, -0.005364772907, 0.999119880574, 6.053382435407, 2150)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.252341130177, 186.456591570625, 5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.070945688951, 1.011699707353, 0.039325842697, 1.006451612903, 0.949911348779), (262.936114228277, 44.360993944573, 262.904494382022, 44.130875576037, 3520.523975489461), (1.225728188893, 1.202135764926, 1.194108342639, 1.195899801834, 16.411611957897), (7.936114228277, 2.308750614216, 7.904494382022, 2.296774193548, 106.25881687981), (1.261956924906, 1.208110273249, 1.230337078652, 1.201843317972, 16.896688472049), (-5.148155434645, 0.151013784156, -5.179775280899, 0.150230414747, -68.930069535741), (0.218906522651, 1.036100040616, 0.187286676397, 1.030725371796, 2.93099965992), (0.597715616797, 1.098569735529, 0.566095770542, 1.092871011204, 8.002978843865), (-4.061076782959, 0.330284748783, -4.092696629213, 0.328571428571, -54.374874378416), (-0.061634159174, 0.989835864082, -0.093254005429, 0.984701186206, -0.825236714702), (-5.178731710099, 0.145971427389, -5.210351556353, 0.145214214718, -69.339463700301), (1.857462542883, 1.306315556197, 1.825842696629, 1.299539170507, 24.870077033685), (-1.183196576925, 0.804878155449, -1.214816423179, 0.80070292781, -15.842144503458), (0.048473778839, 1.007993847619, 0.016853932584, 1.002764976959, 0.649028761547), (-6.015411992885, 0.007993847619, -6.047031839139, 0.007952380307, -80.542006203878), (0.458586138389, 1.075625787763, 0.426966292135, 1.070046082949, 6.140135978523), (0.936114228277, 1.154375307108, 0.904494382022, 1.148387096774, 12.533890957192), (-0.0, 1.0, -0.031619846254, 0.994812596651, -0.0), (0.005617977528, 1.000926464933, -0.026001868726, 0.995734255638, 0.075220646808), (0.478011526451, 1.078829243235, 0.446391680197, 1.073232920807, 6.400227843829), (-0.552504742093, 0.908886024095, -0.584124588347, 0.90417126569, -7.397638003508), (0.209358937095, 1.034525541044, 0.177739090841, 1.029159039788, 2.803164410067), (-0.200160245632, 0.96699142214, -0.231780091887, 0.961975247598, -2.68000059922), (0.185427390534, 1.030578971556, 0.15380754428, 1.025232942748, 2.48273834883), (0.105689165948, 1.017429280486, 0.074069319694, 1.012151464429, 1.415101321329), (0.0, 1.0, -0.031619846254, 0.994812596651, 0.0), (0.132422115864, 1.021837831524, 0.10080226961, 1.016537146535, 1.773036142836), (-0.386176480156, 0.936315343875, -0.41779632641, 0.931458298524, -5.170623142241), (0.323094682086, 1.05328178898, 0.291474835832, 1.047817991501, 4.326003592074), (-0.179917979484, 0.970329589597, -0.211537825738, 0.965296098635, -2.408971328464), (0.068375938267, 1.011275927819, 0.036756092012, 1.006030031685, 0.915504249847), (-0.03606102124, 0.994053149647, -0.067680867494, 0.98889659501, -0.482830934911), (-0.165055669796, 0.972780544356, -0.19667551605, 0.967734339302, -2.209975774957), (0.194371837518, 1.03205400709, 0.162751991264, 1.026700326677, 2.602498010404), (0.20059945091, 1.033081007536, 0.168979604656, 1.027721999658, 2.685881239524), (0.182542676731, 1.030103251216, 0.150922830476, 1.024759690161, 2.444114122042), (0.286619376895, 1.047266618747, 0.254999530641, 1.041834024382, 3.837625695358), (0.23295597089, 1.038416945777, 0.201336124636, 1.033030258235, 3.119111587846), (0.300947414782, 1.049629466338, 0.269327568528, 1.044184614929, 4.029467736727), (-5.989199129604, 0.012316630776, -6.020818975859, 0.012252739444, -80.191034965426), (0.283846761709, 1.046809384674, 0.252226915455, 1.041379162167, 3.80050238779), (-6.032763373653, 0.005132418261, -6.064383219908, 0.005105794338, -80.774328614906), (-4.652313128904, 0.232783514723, -4.683932975158, 0.231575972739, -62.291100482196), (-0.529216437397, 0.912726516079, -0.560836283651, 0.907991835493, -7.085824484574), (-5.970677946048, 0.015370973198, -6.002297792302, 0.015291237761, -79.94304974302)], [(55.363120125424, 1.827578215845, 53.880722617993, 1.787958567266), (53.768917226873, 1.803747774434, 52.286519719443, 1.764644740524), (64.253372458864, 1.960471361098, 62.770974951433, 1.917970752533), (114.682513718101, 2.71429554325, 113.200116210671, 2.655452953297), (80.511444023072, 2.203500038451, 79.029046515641, 2.155730866982), (54.102250560206, 1.808730503093, 52.619853052776, 1.769519449752), (54.102250560206, 1.808730503093, 52.619853052776, 1.769519449752), (65.012362919757, 1.971816891662, 63.529965412327, 1.929070325944), (74.026225872756, 2.106557791445, 72.543828365325, 2.060890208693), (48.870747454563, 1.730529021736, 47.388349947133, 1.693013280356), (42.978793770083, 1.642455002298, 41.496396262653, 1.606848597367), (-50.046486925309, 0.251895805996, -51.528884432739, 0.246435014647), (-61.597760039762, 0.079225227222, -63.080157547192, 0.077507721709), (-66.616850563389, 0.004198928645, -68.099248070819, 0.004107901035)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.124733462428, 0.124733462428, 8.415037499279, 12.0, 8.34375), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.158679331216, 0.283412793644, 7.44707256606, 23.478260869565, 7.413043478261), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.133668259748, 0.417081053392, 6.870716983055, 35.0, 6.857142857143), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.119997763155, 0.537078816547, 6.476438043943, 46.0, 6.45), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.099983119364, 0.637061935911, 6.167109985835, 57.0, 6.228571428571), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.016432440845, 0.653494376755, 5.91253715875, 68.0, 5.833333333333), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.03682187231, 0.690316249065, 5.678071905113, 80.0, 5.714285714286), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.04070461902, 0.731020868085, 5.492205359801, 91.0, 5.625), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.04442004493, 0.775440913016, 5.327574658029, 102.0, 5.388888888889), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.775440913016, 0.0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.224559086984, 1.0, 4.530748050049, 172.714285714286, 4.523364485981)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766, 32, 6.4), 0.059908607, 0.014253212128, 6.098591549296, 0.003085931318, 1.000506263387, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 2153, 0.003085931318, 6.079772079772, -0.015733538205, 0.997418829677, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 2122, -0.015733538205), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 26, 6.5), 0.050434116514, 0.011999079885, 6.098591549296, 0.003085931318, 1.000506263387, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2153, 0.003085931318, 6.076704545455, -0.018801072523, 0.996915584416, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2127, -0.018801072523), ('Path', 8, 0.022471910112, 5.475733430966, (91, 5.492205359801, 43.93764287841, 0.02035230951, 47, 5.875), 0.085291891892, 0.020292300035, 6.101408450704, 0.005902832727, 1.000968390991, 6.065282957646, 0.001397185922, 6.065626658072, 0.001433053727, 2154, 0.005902832727, 6.077586206897, -0.017919411081, 0.997060225648, 6.044616580071, -0.019269191652, 6.045339062728, -0.018854541617, 2103, -0.017919411081), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (125, 5.034215715338, 55.376372868717, 0.025650831641, 55, 5.0), 0.107436488872, 0.025560852487, 6.104225352113, 0.008719734135, 1.001430518595, 6.066651834577, 0.002766062854, 6.066995296191, 0.002801691846, 2155, 0.008719734135, 6.086956521739, -0.008549096238, 0.998597475456, 6.052006120113, -0.01187965161, 6.052548987146, -0.011644617199, 2088, -0.008549096238), ('_', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.098591549296, 0.003085931318, 1.000506263387, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2153, 0.003085931318, 6.076487252125, -0.019018365853, 0.996879936293, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2133, -0.019018365853), ('append', 16, 0.044943820225, 4.475733430966, (181, 4.500154112917, 72.002465806669, 0.033352186726, 70, 4.375), 0.139431101511, 0.033172880603, 6.101408450704, 0.005902832727, 1.000968390991, 6.0682354239, 0.004349652177, 6.068578234674, 0.00438463033, 2154, 0.005902832727, 6.111764705882, 0.016259087905, 1.002667389536, 6.072279857636, 0.008394085913, 6.072825111402, 0.008631507057, 2066, 0.016259087905), ('args', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 25, 6.25), 0.050434116514, 0.011999079885, 6.095774647887, 0.00026902991, 1.000044135782, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2152, 0.00026902991, 6.076704545455, -0.018801072523, 0.996915584416, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2127, -0.018801072523), ('artifacts', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 25, 6.25), 0.050434116514, 0.011999079885, 6.095774647887, 0.00026902991, 1.000044135782, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2152, 0.00026902991, 6.079545454545, -0.015960163432, 0.997381650607, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2128, -0.015960163432), ('base', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766, 30, 6.0), 0.059908607, 0.014253212128, 6.098591549296, 0.003085931318, 1.000506263387, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 2153, 0.003085931318, 6.076923076923, -0.018582541054, 0.996951435661, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 2121, -0.018582541054), ('bool', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 20, 6.666666666667), 0.040249874513, 0.009576086447, 6.092957746479, -0.002547871499, 0.999582008178, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2151, -0.002547871499, 6.082152974504, -0.013352643473, 0.997809428075, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2135, -0.013352643473), ('check', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766, 30, 6.0), 0.059908607, 0.014253212128, 6.095774647887, 0.00026902991, 1.000044135782, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 2152, 0.00026902991, 6.076923076923, -0.018582541054, 0.996951435661, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 2121, -0.018582541054), ('documented', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 19, 6.333333333333), 0.040249874513, 0.009576086447, 6.098591549296, 0.003085931318, 1.000506263387, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2153, 0.003085931318, 6.082152974504, -0.013352643473, 0.997809428075, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2135, -0.013352643473), ('dst', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.098591549296, 0.003085931318, 1.000506263387, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2153, 0.003085931318, 6.082152974504, -0.013352643473, 0.997809428075, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2135, -0.013352643473), ('errors', 23, 0.064606741573, 3.952171474909, (259, 3.983191712313, 91.613409383209, 0.042436151347, 92, 4.0), 0.176986066975, 0.04210780525, 6.107042253521, 0.011536635544, 1.0018926462, 6.069750320557, 0.005864548834, 6.070093015077, 0.005899410732, 2156, 0.011536635544, 6.15015015015, 0.054644532173, 1.008964725094, 6.113384848449, 0.049499076726, 6.113715032837, 0.049521428492, 2036, 0.054644532173), ('failures', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766, 33, 6.6), 0.059908607, 0.014253212128, 6.098591549296, 0.003085931318, 1.000506263387, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 2153, 0.003085931318, 6.074074074074, -0.021431543903, 0.996484041645, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 2120, -0.021431543903), ('findall', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.09014084507, -0.005364772907, 0.999119880574, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2150, -0.005364772907, 6.082152974504, -0.013352643473, 0.997809428075, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2135, -0.013352643473), ('list', 7, 0.019662921348, 5.668378508909, (80, 5.678071905113, 39.746503335788, 0.018410936155, 40, 5.714285714286), 0.077256022676, 0.018380438714, 6.098591549296, 0.003085931318, 1.000506263387, 6.064700405264, 0.000814633541, 6.065044938258, 0.000851333914, 2153, 0.003085931318, 6.074498567335, -0.021007050642, 0.996553682014, 6.043168377395, -0.020717394328, 6.043721043989, -0.020472560355, 2108, -0.021007050642), ('main', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766, 31, 6.2), 0.059908607, 0.014253212128, 6.098591549296, 0.003085931318, 1.000506263387, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 2153, 0.003085931318, 6.076923076923, -0.018582541054, 0.996951435661, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 2121, -0.018582541054), ('missing', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 25, 6.25), 0.050434116514, 0.011999079885, 6.095774647887, 0.00026902991, 1.000044135782, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2152, 0.00026902991, 6.079545454545, -0.015960163432, 0.997381650607, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2128, -0.015960163432), ('name', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 24, 6.0), 0.050434116514, 0.011999079885, 6.098591549296, 0.003085931318, 1.000506263387, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2153, 0.003085931318, 6.076704545455, -0.018801072523, 0.996915584416, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2127, -0.018801072523), ('needle', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.098591549296, 0.003085931318, 1.000506263387, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2153, 0.003085931318, 6.082152974504, -0.013352643473, 0.997809428075, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2135, -0.013352643473), ('ok', 9, 0.025280898876, 5.305808429524, (102, 5.327574658029, 47.948171922257, 0.022210022465, 48, 5.333333333333), 0.092975717364, 0.022120404542, 6.101408450704, 0.005902832727, 1.000968390991, 6.065792280089, 0.001906508366, 6.06613542004, 0.001941815696, 2154, 0.005902832727, 6.077809798271, -0.017695819707, 0.997096906997, 6.046606141692, -0.017279630031, 6.046921156002, -0.017272448342, 2097, -0.017695819707), ('parser', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 27, 6.75), 0.050434116514, 0.011999079885, 6.098591549296, 0.003085931318, 1.000506263387, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2153, 0.003085931318, 6.076704545455, -0.018801072523, 0.996915584416, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2127, -0.018801072523), ('path', 8, 0.022471910112, 5.475733430966, (91, 5.492205359801, 43.93764287841, 0.02035230951, 43, 5.375), 0.085291891892, 0.020292300035, 6.098591549296, 0.003085931318, 1.000506263387, 6.065282957646, 0.001397185922, 6.065626658072, 0.001433053727, 2153, 0.003085931318, 6.077586206897, -0.017919411081, 0.997060225648, 6.044616580071, -0.019269191652, 6.045339062728, -0.018854541617, 2103, -0.017919411081), ('print', 7, 0.019662921348, 5.668378508909, (80, 5.678071905113, 39.746503335788, 0.018410936155, 40, 5.714285714286), 0.077256022676, 0.018380438714, 6.101408450704, 0.005902832727, 1.000968390991, 6.064700405264, 0.000814633541, 6.065044938258, 0.000851333914, 2154, 0.005902832727, 6.077363896848, -0.018141721129, 0.997023754506, 6.043168377395, -0.020717394328, 6.043721043989, -0.020472560355, 2109, -0.018141721129), ('published', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 20, 6.666666666667), 0.040249874513, 0.009576086447, 6.095774647887, 0.00026902991, 1.000044135782, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2152, 0.00026902991, 6.076487252125, -0.019018365853, 0.996879936293, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2133, -0.019018365853), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 28, 7.0), 0.050434116514, 0.011999079885, 6.095774647887, 0.00026902991, 1.000044135782, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2152, 0.00026902991, 6.079545454545, -0.015960163432, 0.997381650607, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2128, -0.015960163432), ('re', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766, 30, 6.0), 0.059908607, 0.014253212128, 6.098591549296, 0.003085931318, 1.000506263387, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 2153, 0.003085931318, 6.076923076923, -0.018582541054, 0.996951435661, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 2121, -0.018582541054), ('read', 6, 0.016853932584, 5.890770930245, (68, 5.91253715875, 35.475222952498, 0.016432440845, 35, 5.833333333333), 0.068817493173, 0.016372778094, 6.095774647887, 0.00026902991, 1.000044135782, 6.064019912531, 0.000134140808, 6.064373235884, 0.000179631539, 2152, 0.00026902991, 6.077142857143, -0.018362760835, 0.996987491771, 6.042331135586, -0.021554636137, 6.042726319851, -0.021467284493, 2115, -0.018362760835), ('read_text', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.095774647887, 0.00026902991, 1.000044135782, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2152, 0.00026902991, 6.082152974504, -0.013352643473, 0.997809428075, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2135, -0.013352643473), ('rel', 16, 0.044943820225, 4.475733430966, (181, 4.500154112917, 72.002465806669, 0.033352186726, 74, 4.625), 0.139431101511, 0.033172880603, 6.104225352113, 0.008719734135, 1.001430518595, 6.0682354239, 0.004349652177, 6.068578234674, 0.00438463033, 2155, 0.008719734135, 6.105882352941, 0.010376734964, 1.001702358363, 6.072279857636, 0.008394085913, 6.072825111402, 0.008631507057, 2064, 0.010376734964), ('replace', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.095774647887, 0.00026902991, 1.000044135782, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2152, 0.00026902991, 6.079320113314, -0.016185504663, 0.997344682184, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2134, -0.016185504663), ('root', 15, 0.042134831461, 4.568842835358, (169, 4.599120563718, 68.986808455767, 0.031955307245, 72, 4.8), 0.133435977377, 0.031746545051, 6.101408450704, 0.005902832727, 1.000968390991, 6.067964294208, 0.004078522485, 6.068307340356, 0.004113736011, 2154, 0.005902832727, 6.102639296188, 0.00713367821, 1.001170317716, 6.067544621821, 0.003658850097, 6.06807192082, 0.003878316476, 2069, 0.00713367821), ('s', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766, 32, 6.4), 0.059908607, 0.014253212128, 6.095774647887, 0.00026902991, 1.000044135782, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 2152, 0.00026902991, 6.076923076923, -0.018582541054, 0.996951435661, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 2121, -0.018582541054), ('sdf', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 27, 6.75), 0.050434116514, 0.011999079885, 6.095774647887, 0.00026902991, 1.000044135782, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2152, 0.00026902991, 6.076704545455, -0.018801072523, 0.996915584416, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2127, -0.018801072523), ('self_test', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 20, 6.666666666667), 0.040249874513, 0.009576086447, 6.092957746479, -0.002547871499, 0.999582008178, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2151, -0.002547871499, 6.076487252125, -0.019018365853, 0.996879936293, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2133, -0.019018365853), ('set', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 20, 6.666666666667), 0.040249874513, 0.009576086447, 6.095774647887, 0.00026902991, 1.000044135782, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2152, 0.00026902991, 6.079320113314, -0.016185504663, 0.997344682184, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2134, -0.016185504663), ('shutil', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.095774647887, 0.00026902991, 1.000044135782, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2152, 0.00026902991, 6.076487252125, -0.019018365853, 0.996879936293, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2133, -0.019018365853), ('sorted', 9, 0.025280898876, 5.305808429524, (102, 5.327574658029, 47.948171922257, 0.022210022465, 49, 5.444444444444), 0.092975717364, 0.022120404542, 6.098591549296, 0.003085931318, 1.000506263387, 6.065792280089, 0.001906508366, 6.06613542004, 0.001941815696, 2153, 0.003085931318, 6.080691642651, -0.014813975326, 0.99756968884, 6.046606141692, -0.017279630031, 6.046921156002, -0.017272448342, 2098, -0.014813975326), ('str', 13, 0.036516853933, 4.775293712825, (147, 4.800327655164, 62.404259517127, 0.02890621165, 59, 4.538461538462), 0.120870106332, 0.028756924118, 6.101408450704, 0.005902832727, 1.000968390991, 6.067360847171, 0.003475075448, 6.067703632524, 0.00351002818, 2154, 0.005902832727, 6.096209912536, 0.000704294559, 1.000115543255, 6.05905587301, -0.004829898713, 6.059688880887, -0.004504723458, 2079, 0.000704294559), ('subscribed', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.092957746479, -0.002547871499, 0.999582008178, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2151, -0.002547871499, 6.079320113314, -0.016185504663, 0.997344682184, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2134, -0.016185504663), ('target', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839, 21, 7.0), 0.040249874513, 0.009576086447, 6.095774647887, 0.00026902991, 1.000044135782, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 2152, 0.00026902991, 6.084985835694, -0.010519782283, 0.998274173966, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 2136, -0.010519782283), ('tmp', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 25, 6.25), 0.050434116514, 0.011999079885, 6.095774647887, 0.00026902991, 1.000044135782, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2152, 0.00026902991, 6.076704545455, -0.018801072523, 0.996915584416, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2127, -0.018801072523), ('warnings', 13, 0.036516853933, 4.775293712825, (147, 4.800327655164, 62.404259517127, 0.02890621165, 62, 4.769230769231), 0.120870106332, 0.028756924118, 6.107042253521, 0.011536635544, 1.0018926462, 6.067360847171, 0.003475075448, 6.067703632524, 0.00351002818, 2156, 0.011536635544, 6.099125364431, 0.003619746454, 1.000593838589, 6.05905587301, -0.004829898713, 6.059688880887, -0.004504723458, 2080, 0.003619746454), ('work', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315, 26, 6.5), 0.050434116514, 0.011999079885, 6.101408450704, 0.005902832727, 1.000968390991, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 2154, 0.005902832727, 6.076704545455, -0.018801072523, 0.996915584416, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 2127, -0.018801072523)], (45, (-0.01258894617, -0.017695819707, -0.021431543903, 0.054644532173), (0.002647746655, 0.003085931318, -0.005364772907, 0.011536635544)), ((0, 38, 1, 3, 3, 0), ([], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'subscribed', 'target', 'tmp', 'work'], ['REQUIRED'], ['root', 'str', 'warnings'], ['append', 'errors', 'rel'], []), [('errors', 23, 3.952171474909, 259, 0.054644532173, 0.011536635544), ('append', 16, 4.475733430966, 181, 0.016259087905, 0.005902832727), ('rel', 16, 4.475733430966, 181, 0.010376734964, 0.008719734135), ('root', 15, 4.568842835358, 169, 0.00713367821, 0.005902832727), ('str', 13, 4.775293712825, 147, 0.000704294559, 0.005902832727), ('warnings', 13, 4.775293712825, 147, 0.003619746454, 0.011536635544), ('REQUIRED', 11, 5.016301812329, 125, -0.008549096238, 0.008719734135), ('ok', 9, 5.305808429524, 102, -0.017695819707, 0.005902832727), ('sorted', 9, 5.305808429524, 102, -0.014813975326, 0.003085931318), ('Path', 8, 5.475733430966, 91, -0.017919411081, 0.005902832727)], [('_', 3, 6.890770930245, 35, -0.019018365853, 0.003085931318), ('bool', 3, 6.890770930245, 35, -0.013352643473, -0.002547871499), ('documented', 3, 6.890770930245, 35, -0.013352643473, 0.003085931318), ('dst', 3, 6.890770930245, 35, -0.013352643473, 0.003085931318), ('findall', 3, 6.890770930245, 35, -0.013352643473, -0.005364772907), ('needle', 3, 6.890770930245, 35, -0.013352643473, 0.003085931318), ('published', 3, 6.890770930245, 35, -0.019018365853, 0.00026902991), ('read_text', 3, 6.890770930245, 35, -0.013352643473, 0.00026902991), ('replace', 3, 6.890770930245, 35, -0.016185504663, 0.00026902991), ('self_test', 3, 6.890770930245, 35, -0.019018365853, -0.002547871499)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-tans inventory")
 if any("identifier-tans" in t for t in md_texts): p.append("md identifier-tans anchor divergence")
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
  self.assertTrue(problems(src,["identifier-tans"]))
if __name__=="__main__": unittest.main()
