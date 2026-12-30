import ast,collections,math,os,unittest
# Distinct case-sensitively; rANS quantized-frequency profile.
# Variant note: dis-merged pinned literally as f_i<2 merged, as stated.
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
 base=Brans0/N if N else 0.0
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
 ideal=[-math.log2(q0[t]/M0) for t in x]
 sb=sorted(ideal)
 def q7(q):
  if not sb: return 0.0
  h=(len(sb)-1)*q; lo=int(math.floor(h)); hi=min(lo+1,len(sb)-1)
  return sb[lo]+(h-lo)*(sb[hi]-sb[lo])
 deciles=[r12(q7(q/10)) for q in range(1,10)]
 bands=[(0,1),(1,2),(2,4),(4,6),(6,8),(8,10),(10,None)]
 band_rows=[]
 for lo,hi in bands:
  c=sum(1 for b in ideal if b>=lo and (hi is None or b<hi))
  band_rows.append((lo,hi,c,r12(c/N) if N else 0.0))
 errs={v:abs(q0[v]/M0-ps[v]) for v in freq}
 rel={v:errs[v]/ps[v] if ps[v] else 0.0 for v in freq}
 max_abs_id=max(errs,key=lambda v:(errs[v],v)) if errs else None
 max_rel_id=max(rel,key=lambda v:(rel[v],v)) if rel else None
 Hq=-sum((q0[v]/M0)*math.log2(q0[v]/M0) for v in freq)
 kl_pq=sum(ps[v]*math.log2(ps[v]/(q0[v]/M0)) for v in freq)
 kl_qp=sum((q0[v]/M0)*math.log2((q0[v]/M0)/ps[v]) for v in freq)
 js=0.5*sum(ps[v]*math.log2(ps[v]/((ps[v]+q0[v]/M0)/2)) for v in freq)+0.5*sum((q0[v]/M0)*math.log2((q0[v]/M0)/((ps[v]+q0[v]/M0)/2)) for v in freq)
 emit_counts=[r[5] for r in rrecs0]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  M0,int(math.log2(M0)),cross0,cross0-Hbits,cross0/Hbits if Hbits else 0.0,
  Hbits/cross0 if cross0 else 0.0,Hq,
  sum(errs.values()),math.sqrt(sum(e*e for e in errs.values())),
  kl_pq,kl_qp,js,errs[max_abs_id] if max_abs_id else 0.0,
  rel[max_rel_id] if max_rel_id else 0.0,
  sum(1 for v in freq if q0[v]==1),
  xfin0,E0,E0+4,Brans0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,
  math.log2(xfin0/(1<<23))+8*E0,
  (math.log2(xfin0/(1<<23))+8*E0)/N if N else 0.0,
  E0/N if N else 0.0,
  sum(1 for c in emit_counts if c==0),sum(1 for c in emit_counts if c==0)/N if N else 0.0,
  sum(1 for c in emit_counts if c==1),sum(1 for c in emit_counts if c==1)/N if N else 0.0,
  sum(1 for c in emit_counts if c>=2),sum(1 for c in emit_counts if c>=2)/N if N else 0.0,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N,
  Bdmc0/N if N else 0.0,len(states0)))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0,Bppm0,Bctw0,Brep0,Bdmc0)
 comp_rows=[tuple(r12(v) for v in (Brans0-Tx,Brans0/Tx if Tx else 0.0,Tx-Brans0)) for Tx in totals]
 ranked_q=sorted(freq,key=lambda v:(-freq[v],v))
 dist=(stats(ideal),deciles,band_rows,
  [(v,freq[v],q0[v],r12(q0[v]/M0),r12(ps[v])) for v in ranked_q[:10]],
  [(v,freq[v],q0[v],r12(q0[v]/M0),r12(ps[v])) for v in sorted(freq,key=lambda v:(freq[v],v))[:10]],
  max_abs_id,max_rel_id,dec_ok0,dec_state0,dec_cons0)
 cw_top=(rrecs0[:10],rrecs0[-10:])
 cw_bot=()
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  cum=sum(ideal[:k])
  row=[k,cum,cum/k if k else 0.0]
  row+=[cum/k-prev,(cum/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cum/k
 merges=pref
 def var_row(seq,**kw):
  cr2,B2,E2,xf2,_,_,_,_,ok2,_,_,M2=rans(seq,**kw)
  n=len(seq)
  return tuple(r12(v) for v in (cr2,B2/n if n else 0.0,E2,xf2,M2,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,M=256),var_row(x,M=1024),var_row(x,M=16384),
  var_row(x,M=65536),var_row(x,alloc="pure"),
  var_row(x,alpha_order="freq"),var_row(x,forward=True),
  var_row(x,L=1<<16),var_row(x,L=1<<20),var_row(x,L=1<<26),
  var_row(x,flush=None),var_row(x,flush=8),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Brans0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Brans0/(2*N) if N else 0.0))]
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
  cr2,B2,E2,xf2,_,_,_,_,ok2,_,_,M2=rans(seq2)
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
 ent_comps=[(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   r12(ib/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib/sum(ideal) if ideal else 0.0)),r12(ib/(k*obs)) if obs else 0.0,r12(sum(q0[v] for v in ids_k)/len(ids_k)) if ids_k else 0.0))
  _cum_cov[0]+=ib/sum(ideal) if ideal else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(ideal[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib_g/sum(ideal) if ideal else 0.0)),r12(ib_g/gttok) if gttok else 0.0,r12(sum(q0[v] for v in ids_g)/len(ids_g)) if ids_g else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   cr2,B2,E2,xf2,_,_,_,_,ok2,_,_,M2=rans(seq2)
   return Hb2,B2/N2 if N2 else 0.0,cr2,E2,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(q0[v],r12(-math.log2(q0[v]/M0)),r12(f*(-math.log2(q0[v]/M0))),r12(f*(-math.log2(q0[v]/M0))/sum(ideal)) if ideal else 0.0),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-cross0),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-cross0),r12(At),r12(Rt)))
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 4096, 12, 6.064193604345, 0.000307832621, 1.000050764911, 0.999949237666, 6.087502113263, 0.016338219803, 0.002580912025, 0.000307832621, 0.000310136106, 7.72421e-05, 0.001374319698, 0.04296875, 0, 969068626, 269, 273, 2184, 6.134831460674, 0.070945688951, 1.011699707353, 0.988435592827, 2158.852023594898, 6.064191077514, 0.755617977528, 88, 0.247191011236, 267, 0.75, 1, 0.002808988764, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14), [(-308, 0.876404494382, 308), (-664, 0.766853932584, 664), (8.0, 1.003676470588, -8.0), (25.256665266521, 1.011699707353, -25.256665266521), (23.256665266521, 1.010763270627, -23.256665266521), (-636, 0.774468085106, 636), (47.198425932584, 1.022088352286, -47.198425932584), (-187.530094313088, 0.92092442986, 187.530094313088), (-52.674056797218, 0.976449828871, 52.674056797218), (-424, 0.837423312883, 424), (-411.102569979442, 0.841585232609, 411.102569979442)], ((6.064193604345, 6.167109985835, 1.27624526299, 3.983191712313, 8.415037499279), [4.500154112917, 4.800327655164, 5.180895186683, 5.678071905113, 6.167109985835, 6.476438043943, 6.870716983055, 7.415037499279, 7.476438043943], [(0, 1, 0, 0.0), (1, 2, 0, 0.0), (2, 4, 23, 0.064606741573), (4, 6, 138, 0.387640449438), (6, 8, 163, 0.457865168539), (8, 10, 32, 0.089887640449), (10, None, 0, 0.0)], [('errors', 23, 259, 0.063232421875, 0.064606741573), ('append', 16, 181, 0.044189453125, 0.044943820225), ('rel', 16, 181, 0.044189453125, 0.044943820225), ('root', 15, 169, 0.041259765625, 0.042134831461), ('str', 13, 147, 0.035888671875, 0.036516853933), ('warnings', 13, 147, 0.035888671875, 0.036516853933), ('REQUIRED', 11, 125, 0.030517578125, 0.030898876404), ('ok', 9, 102, 0.02490234375, 0.025280898876), ('sorted', 9, 102, 0.02490234375, 0.025280898876), ('Path', 8, 91, 0.022216796875, 0.022471910112)], [('ArgumentParser', 1, 12, 0.0029296875, 0.002808988764), ('JSONDecodeError', 1, 12, 0.0029296875, 0.002808988764), ('OSError', 1, 12, 0.0029296875, 0.002808988764), ('TemporaryDirectory', 1, 12, 0.0029296875, 0.002808988764), ('__doc__', 1, 12, 0.0029296875, 0.002808988764), ('__file__', 1, 12, 0.0029296875, 0.002808988764), ('__name__', 1, 12, 0.0029296875, 0.002808988764), ('action', 1, 12, 0.0029296875, 0.002808988764), ('any', 1, 12, 0.0029296875, 0.002808988764), ('argparse', 1, 12, 0.0029296875, 0.002808988764)], 'errors', 'write_text', False, 4281, 269), ([(356, 'main', 57, 1838, 8388608, 0, 602801998), (355, 'sys', 12, 3670, 602801998, 1, 803737181), (354, 'exit', 12, 1489, 803737181, 1, 1071650259), (353, '__name__', 12, 474, 1071650259, 1, 1428865503), (352, 'print', 80, 2366, 1428865503, 1, 285772159), (351, 'error', 24, 1182, 285772159, 1, 190514343), (350, 'print', 80, 2366, 190514343, 1, 38103394), (349, 'errors', 259, 1206, 38103394, 0, 602592529), (348, 'error', 24, 1182, 602592529, 1, 401728675), (347, 'errors', 259, 1206, 401728675, 1, 24815004)], [(10, 'rel', 181, 2687, 86371751, 0, 1954577203), (9, 'Path', 91, 139, 1954577203, 1, 343658711), (8, 'root', 169, 2939, 343658711, 1, 32537516), (7, 'read', 68, 2584, 32537516, 0, 1959905876), (6, 'REQUIRED', 125, 230, 1959905876, 1, 250867949), (5, 'ROS2_ARTIFACT_SUFFIXES', 24, 379, 250867949, 1, 167244163), (4, 'ROS2_ARTIFACT_NAMES', 24, 355, 167244163, 1, 111493492), (3, 'EXPECTED_SUBSCRIBE', 46, 69, 111493492, 1, 38776940), (2, 'EXPECTED_PUBLISH', 57, 12, 38776940, 1, 10883107), (1, 'EXPECTED_SUBSCRIBE', 46, 69, 10883107, 0, 969068626)]), (), (), (), [(1, 6.476438043943, 6.476438043943, 0.0, 0.0), (2, 12.643548029778, 6.321774014889, -0.154664029054, 0.976118967246), (4, 26.535023573, 6.63375589325, 0.311981878361, 1.049350368682), (8, 49.495934510084, 6.186991813761, -0.446764079489, 0.93265292141), (16, 92.473978452098, 5.779623653256, -0.407368160504, 0.934157313802), (32, 175.389315839208, 5.480916119975, -0.298707533281, 0.948317130803), (64, 354.443971355732, 5.538187052433, 0.057270932458, 1.010449153245), (128, 741.888028497601, 5.796000222638, 0.257813170204, 1.046551907287), (256, 1505.844109746141, 5.882203553696, 0.086203331058, 1.014872899887), (356, 2158.852923146649, 6.064193604345, 0.181990050649, 1.030939094336)], [(6.146599759859, 6.224719101124, 273, 153068037, 256, 0.089887640449, 1.014652014652), (6.072668566522, 6.157303370787, 270, 30663703, 1024, 0.022471910112, 1.003663003663), (6.063921758987, 6.134831460674, 269, 905986399, 16384, 0.0, 1.0), (6.063888233569, 6.134831460674, 269, 904529225, 65536, 0.0, 1.0), (6.064037507409, 6.134831460674, 269, 931500144, 4096, 0.0, 1.0), (6.064193604345, 6.134831460674, 269, 969599167, 4096, 0.0, 1.0), (6.064193604345, 6.134831460674, 269, 970102628, 4096, 0.0, 1.0), (6.064193604345, 6.134831460674, 269, 8388722, 4096, 0.0, 1.0), (6.064193604345, 6.134831460674, 269, 122912856, 4096, 0.0, 1.0), (6.064193604345, 6.134831460674, 269, 7758733420, 4096, 0.0, 1.0), (6.064193604345, 6.128797819087, 269, 969068626, 4096, -0.006033641587, 0.99901649432), (6.064193604345, 6.224719101124, 269, 969068626, 4096, 0.089887640449, 1.014652014652), (6.064193604345, 6.134831460674, 269, 970102628, 4096, 0.0, 1.0), (5.614671504241, 5.685393258427, 249, 947945937, 4096, -0.449438202247, 0.92673992674), (5.689922086162, 5.777777777778, 230, 97292388, 4096, -0.357053682896, 0.941798941799), (5.614671504241, 5.685393258427, 249, 947945937, 4096, -0.449438202247, 0.92673992674), (4.104818795895, 4.179775280899, 182, 334379107, 4096, -1.955056179775, 0.681318681319), (5.586822993093, 5.662921348315, 248, 252286041, 4096, -0.47191011236, 0.923076923077), (6.063169895147, 6.134831460674, 269, 754647557, 4096, 0.0, 1.0)], 0.5979897507806657, [], [(6.162464985994, 0.02763352532, 1.004504365849, 6.074971619457, 271), (6.129577464789, -0.005253995885, 0.999143579425, 6.053382435407, 268)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(1.225728188893, 1.202135764926, 1.154782499942, 1.188233777463, 16.411611957897), (7.936114228277, 2.308750614216, 7.865168539326, 2.282051282051, 106.25881687981), (1.261956924906, 1.208110273249, 1.191011235955, 1.194139194139, 16.896688472049), (-5.148155434645, 0.151013784156, -5.219101123596, 0.149267399267, -68.930069535741), (0.218906522651, 1.036100040616, 0.1479608337, 1.024118157874, 2.93099965992), (0.597715616797, 1.098569735529, 0.526769927846, 1.085865427799, 8.002978843865), (-4.061076782959, 0.330284748783, -4.13202247191, 0.326465201465, -54.374874378416), (-0.061634159174, 0.989835864082, -0.132579848125, 0.978388999115, -0.825236714702), (-5.178731710099, 0.145971427389, -5.24967739905, 0.144283354367, -69.339463700301), (1.857462542883, 1.306315556197, 1.786516853933, 1.291208791209, 24.870077033685), (-1.183196576925, 0.804878155449, -1.254142265876, 0.795570216734, -15.842144503458), (0.048473778839, 1.007993847619, -0.022471910112, 0.996336996337, 0.649028761547), (-6.015411992885, 0.007993847619, -6.086357681836, 0.00790140351, -80.542006203878), (0.458586138389, 1.075625787763, 0.387640449438, 1.063186813187, 6.140135978523), (0.936114228277, 1.154375307108, 0.865168539326, 1.141025641026, 12.533890957192), (-0.0, 1.0, -0.070945688951, 0.988435592827, -0.0), (0.005617977528, 1.000926464933, -0.065327711423, 0.989351343742, 0.075220646808), (0.478011526451, 1.078829243235, 0.4070658375, 1.066353222596, 6.400227843829), (-0.552504742093, 0.908886024095, -0.623450431044, 0.898375296039, -7.397638003508), (0.209358937095, 1.034525541044, 0.138413248144, 1.022561866456, 2.803164410067), (-0.200160245632, 0.96699142214, -0.271105934583, 0.955808739601, -2.68000059922), (0.185427390534, 1.030578971556, 0.114481701583, 1.018660936705, 2.48273834883), (0.105689165948, 1.017429280486, 0.034743476997, 1.005663314016, 1.415101321329), (0.0, 1.0, -0.070945688951, 0.988435592827, 0.0), (0.132422115864, 1.021837831524, 0.061476426913, 1.010020882775, 1.773036142836), (-0.386176480156, 0.936315343875, -0.457122169107, 0.925487411995, -5.170623142241), (0.323094682086, 1.05328178898, 0.252148993135, 1.041101209504, 4.326003592074), (-0.179917979484, 0.970329589597, -0.250863668434, 0.959108303131, -2.408971328464), (0.068375938267, 1.011275927819, -0.002569750684, 0.999581121225, 0.915504249847), (-0.03606102124, 0.994053149647, -0.10700671019, 0.982557514273, -0.482830934911), (-0.165055669796, 0.972780544356, -0.236001358747, 0.96153091405, -2.209975774957), (0.194371837518, 1.03205400709, 0.123426148567, 1.020118914327, 2.602498010404), (0.20059945091, 1.033081007536, 0.129653761959, 1.021134038122, 2.685881239524), (0.182542676731, 1.030103251216, 0.11159698778, 1.018190717788, 2.444114122042), (0.286619376895, 1.047266618747, 0.215673687944, 1.035155601148, 3.837625695358), (0.23295597089, 1.038416945777, 0.162010281939, 1.0264082694, 3.119111587846), (0.300947414782, 1.049629466338, 0.230001725832, 1.037491123808, 4.029467736727), (-5.989199129604, 0.012316630776, -6.060144818555, 0.012174196243, -80.191034965426), (0.283846761709, 1.046809384674, 0.212901072758, 1.034703654717, 3.80050238779), (-6.032763373653, 0.005132418261, -6.103709062604, 0.005073064887, -80.774328614906), (-4.652313128904, 0.232783514723, -4.723258817855, 0.230091511375, -62.291100482196), (-0.529216437397, 0.912726516079, -0.600162126347, 0.902171375009, -7.085824484574), (-5.970677946048, 0.015370973198, -6.041623634999, 0.015193217006, -79.94304974302)], [(55.363120125424, 1.827578215845, 51.991139052073, 1.739879585028), (53.768917226873, 1.803747774434, 50.396936153523, 1.71719267721), (64.253372458864, 1.960471361098, 60.881391385513, 1.866395686178), (114.682513718101, 2.71429554325, 111.310532644751, 2.584046670336), (80.511444023072, 2.203500038451, 77.139462949721, 2.09776232791), (54.102250560206, 1.808730503093, 50.730269486856, 1.72193630339), (54.102250560206, 1.808730503093, 50.730269486856, 1.72193630339), (65.012362919757, 1.971816891662, 61.640381846407, 1.877196787241), (74.026225872756, 2.106557791445, 70.654244799406, 2.005471976105), (48.870747454563, 1.730529021736, 45.498766381213, 1.64748741811), (42.978793770083, 1.642455002298, 39.606812696733, 1.56363974086), (-50.046486925309, 0.251895805996, -53.418467998659, 0.239808270096), (-61.597760039762, 0.079225227222, -64.969741113112, 0.075423505417), (-66.616850563389, 0.004198928645, -69.988831636739, 0.003997437792)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.124733462428, 0.124733462428, 8.415037499279, 12.0), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.158679331216, 0.283412793644, 7.44707256606, 23.478260869565), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.133668259748, 0.417081053392, 6.870716983055, 35.0), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.119997763155, 0.537078816547, 6.476438043943, 46.0), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.099983119364, 0.637061935911, 6.167109985835, 57.0), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.016432440845, 0.653494376755, 5.91253715875, 68.0), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.03682187231, 0.690316249065, 5.678071905113, 80.0), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.04070461902, 0.731020868085, 5.492205359801, 91.0), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.04442004493, 0.775440913016, 5.327574658029, 102.0), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.775440913016, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.224559086984, 1.0, 4.530748050049, 172.714285714286)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766), 0.059908607, 0.014253212128, 6.152112676056, 0.017281215382, 1.002816901408, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 269, 0.017281215382, 6.131054131054, -0.00377732962, 0.999384281436, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 265, -0.00377732962), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('Path', 8, 0.022471910112, 5.475733430966, (91, 5.492205359801, 43.93764287841, 0.02035230951), 0.085291891892, 0.020292300035, 6.152112676056, 0.017281215382, 1.002816901408, 6.065282957646, 0.001397185922, 6.065626658072, 0.001433053727, 269, 0.017281215382, 6.114942528736, -0.019888931939, 0.996758031241, 6.044616580071, -0.019269191652, 6.045339062728, -0.018854541617, 262, -0.019888931939), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (125, 5.034215715338, 55.376372868717, 0.025650831641), 0.107436488872, 0.025560852487, 6.152112676056, 0.017281215382, 1.002816901408, 6.066651834577, 0.002766062854, 6.066995296191, 0.002801691846, 269, 0.017281215382, 6.144927536232, 0.010096075558, 1.001645697298, 6.052006120113, -0.01187965161, 6.052548987146, -0.011644617199, 261, 0.010096075558), ('_', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('append', 16, 0.044943820225, 4.475733430966, (181, 4.500154112917, 72.002465806669, 0.033352186726), 0.139431101511, 0.033172880603, 6.152112676056, 0.017281215382, 1.002816901408, 6.0682354239, 0.004349652177, 6.068578234674, 0.00438463033, 269, 0.017281215382, 6.164705882353, 0.029874421679, 1.004869640164, 6.072279857636, 0.008394085913, 6.072825111402, 0.008631507057, 258, 0.029874421679), ('args', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('artifacts', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('base', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766), 0.059908607, 0.014253212128, 6.152112676056, 0.017281215382, 1.002816901408, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 269, 0.017281215382, 6.131054131054, -0.00377732962, 0.999384281436, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 265, -0.00377732962), ('bool', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('check', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766), 0.059908607, 0.014253212128, 6.152112676056, 0.017281215382, 1.002816901408, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 269, 0.017281215382, 6.131054131054, -0.00377732962, 0.999384281436, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 265, -0.00377732962), ('documented', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('dst', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('errors', 23, 0.064606741573, 3.952171474909, (259, 3.983191712313, 91.613409383209, 0.042436151347), 0.176986066975, 0.04210780525, 6.152112676056, 0.017281215382, 1.002816901408, 6.069750320557, 0.005864548834, 6.070093015077, 0.005899410732, 269, 0.017281215382, 6.198198198198, 0.063366737524, 1.010329010329, 6.113384848449, 0.049499076726, 6.113715032837, 0.049521428492, 254, 0.063366737524), ('failures', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766), 0.059908607, 0.014253212128, 6.152112676056, 0.017281215382, 1.002816901408, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 269, 0.017281215382, 6.131054131054, -0.00377732962, 0.999384281436, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 265, -0.00377732962), ('findall', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('list', 7, 0.019662921348, 5.668378508909, (80, 5.678071905113, 39.746503335788, 0.018410936155), 0.077256022676, 0.018380438714, 6.152112676056, 0.017281215382, 1.002816901408, 6.064700405264, 0.000814633541, 6.065044938258, 0.000851333914, 269, 0.017281215382, 6.120343839542, -0.014487621133, 0.997638464687, 6.043168377395, -0.020717394328, 6.043721043989, -0.020472560355, 263, -0.014487621133), ('main', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766), 0.059908607, 0.014253212128, 6.152112676056, 0.017281215382, 1.002816901408, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 269, 0.017281215382, 6.131054131054, -0.00377732962, 0.999384281436, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 265, -0.00377732962), ('missing', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('name', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('needle', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('ok', 9, 0.025280898876, 5.305808429524, (102, 5.327574658029, 47.948171922257, 0.022210022465), 0.092975717364, 0.022120404542, 6.152112676056, 0.017281215382, 1.002816901408, 6.065792280089, 0.001906508366, 6.06613542004, 0.001941815696, 269, 0.017281215382, 6.132564841499, -0.002266619176, 0.999630532772, 6.046606141692, -0.017279630031, 6.046921156002, -0.017272448342, 262, -0.002266619176), ('parser', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('path', 8, 0.022471910112, 5.475733430966, (91, 5.492205359801, 43.93764287841, 0.02035230951), 0.085291891892, 0.020292300035, 6.152112676056, 0.017281215382, 1.002816901408, 6.065282957646, 0.001397185922, 6.065626658072, 0.001433053727, 269, 0.017281215382, 6.114942528736, -0.019888931939, 0.996758031241, 6.044616580071, -0.019269191652, 6.045339062728, -0.018854541617, 262, -0.019888931939), ('print', 7, 0.019662921348, 5.668378508909, (80, 5.678071905113, 39.746503335788, 0.018410936155), 0.077256022676, 0.018380438714, 6.152112676056, 0.017281215382, 1.002816901408, 6.064700405264, 0.000814633541, 6.065044938258, 0.000851333914, 269, 0.017281215382, 6.120343839542, -0.014487621133, 0.997638464687, 6.043168377395, -0.020717394328, 6.043721043989, -0.020472560355, 263, -0.014487621133), ('published', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('re', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766), 0.059908607, 0.014253212128, 6.152112676056, 0.017281215382, 1.002816901408, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 269, 0.017281215382, 6.131054131054, -0.00377732962, 0.999384281436, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 265, -0.00377732962), ('read', 6, 0.016853932584, 5.890770930245, (68, 5.91253715875, 35.475222952498, 0.016432440845), 0.068817493173, 0.016372778094, 6.152112676056, 0.017281215382, 1.002816901408, 6.064019912531, 0.000134140808, 6.064373235884, 0.000179631539, 269, 0.017281215382, 6.125714285714, -0.00911717496, 0.998513867085, 6.042331135586, -0.021554636137, 6.042726319851, -0.021467284493, 264, -0.00911717496), ('read_text', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('rel', 16, 0.044943820225, 4.475733430966, (181, 4.500154112917, 72.002465806669, 0.033352186726), 0.139431101511, 0.033172880603, 6.152112676056, 0.017281215382, 1.002816901408, 6.0682354239, 0.004349652177, 6.068578234674, 0.00438463033, 269, 0.017281215382, 6.164705882353, 0.029874421679, 1.004869640164, 6.072279857636, 0.008394085913, 6.072825111402, 0.008631507057, 258, 0.029874421679), ('replace', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('root', 15, 0.042134831461, 4.568842835358, (169, 4.599120563718, 68.986808455767, 0.031955307245), 0.133435977377, 0.031746545051, 6.152112676056, 0.017281215382, 1.002816901408, 6.067964294208, 0.004078522485, 6.068307340356, 0.004113736011, 269, 0.017281215382, 6.146627565982, 0.011796105308, 1.001922808374, 6.067544621821, 0.003658850097, 6.06807192082, 0.003878316476, 258, 0.011796105308), ('s', 5, 0.01404494382, 6.153805336079, (57, 6.167109985835, 30.835549929176, 0.014283302766), 0.059908607, 0.014253212128, 6.152112676056, 0.017281215382, 1.002816901408, 6.063201619417, -0.000684152306, 6.063545930718, -0.000647673627, 269, 0.017281215382, 6.131054131054, -0.00377732962, 0.999384281436, 6.042198655586, -0.021687116137, 6.042519170505, -0.02167443384, 265, -0.00377732962), ('sdf', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('self_test', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('set', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('shutil', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('sorted', 9, 0.025280898876, 5.305808429524, (102, 5.327574658029, 47.948171922257, 0.022210022465), 0.092975717364, 0.022120404542, 6.152112676056, 0.017281215382, 1.002816901408, 6.065792280089, 0.001906508366, 6.06613542004, 0.001941815696, 269, 0.017281215382, 6.132564841499, -0.002266619176, 0.999630532772, 6.046606141692, -0.017279630031, 6.046921156002, -0.017272448342, 262, -0.002266619176), ('str', 13, 0.036516853933, 4.775293712825, (147, 4.800327655164, 62.404259517127, 0.02890621165), 0.120870106332, 0.028756924118, 6.152112676056, 0.017281215382, 1.002816901408, 6.067360847171, 0.003475075448, 6.067703632524, 0.00351002818, 269, 0.017281215382, 6.134110787172, -0.000720673502, 0.999882527579, 6.05905587301, -0.004829898713, 6.059688880887, -0.004504723458, 259, -0.000720673502), ('subscribed', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('target', 3, 0.008426966292, 6.890770930245, (35, 6.870716983055, 20.612150949165, 0.009547732839), 0.040249874513, 0.009576086447, 6.129577464789, -0.005253995885, 0.999143579425, 6.060793864566, -0.003091907158, 6.061145147064, -0.003048457281, 268, -0.005253995885, 6.118980169972, -0.015851290702, 0.997416181552, 6.044649361406, -0.019236410317, 6.044956499231, -0.019237105113, 266, -0.015851290702), ('tmp', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038), ('warnings', 13, 0.036516853933, 4.775293712825, (147, 4.800327655164, 62.404259517127, 0.02890621165), 0.120870106332, 0.028756924118, 6.152112676056, 0.017281215382, 1.002816901408, 6.067360847171, 0.003475075448, 6.067703632524, 0.00351002818, 269, 0.017281215382, 6.134110787172, -0.000720673502, 0.999882527579, 6.05905587301, -0.004829898713, 6.059688880887, -0.004504723458, 259, -0.000720673502), ('work', 4, 0.011235955056, 6.475733430966, (46, 6.476438043943, 25.905752175772, 0.011999776315), 0.050434116514, 0.011999079885, 6.152112676056, 0.017281215382, 1.002816901408, 6.062174780046, -0.001710991677, 6.062521132202, -0.001672472143, 269, 0.017281215382, 6.113636363636, -0.021195097038, 0.996545121545, 6.042903872357, -0.020981899366, 6.043154567182, -0.021039037162, 265, -0.021195097038)], (45, (-0.008869943384, -0.015851290702, -0.021195097038, 0.063366737524), (0.010270260766, 0.017281215382, -0.005253995885, 0.017281215382)), ((0, 28, 12, 0, 5, 0), ([], ['EXPECTED_SUBSCRIBE', 'Path', '_', 'args', 'artifacts', 'bool', 'documented', 'dst', 'findall', 'list', 'missing', 'name', 'needle', 'parser', 'path', 'print', 'published', 'rcl_hits', 'read_text', 'replace', 'sdf', 'self_test', 'set', 'shutil', 'subscribed', 'target', 'tmp', 'work'], ['EXPECTED_PUBLISH', 'base', 'check', 'failures', 'main', 'ok', 're', 'read', 's', 'sorted', 'str', 'warnings'], [], ['REQUIRED', 'append', 'errors', 'rel', 'root'], []), [('errors', 23, 3.952171474909, 259, 0.063366737524, 0.017281215382), ('append', 16, 4.475733430966, 181, 0.029874421679, 0.017281215382), ('rel', 16, 4.475733430966, 181, 0.029874421679, 0.017281215382), ('root', 15, 4.568842835358, 169, 0.011796105308, 0.017281215382), ('str', 13, 4.775293712825, 147, -0.000720673502, 0.017281215382), ('warnings', 13, 4.775293712825, 147, -0.000720673502, 0.017281215382), ('REQUIRED', 11, 5.016301812329, 125, 0.010096075558, 0.017281215382), ('ok', 9, 5.305808429524, 102, -0.002266619176, 0.017281215382), ('sorted', 9, 5.305808429524, 102, -0.002266619176, 0.017281215382), ('Path', 8, 5.475733430966, 91, -0.019888931939, 0.017281215382)], [('_', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('bool', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('documented', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('dst', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('findall', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('needle', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('published', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('read_text', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('replace', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885), ('self_test', 3, 6.890770930245, 35, -0.015851290702, -0.005253995885)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-rans inventory")
 if any("identifier-rans" in t for t in md_texts): p.append("md identifier-rans anchor divergence")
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
  self.assertTrue(problems(src,["identifier-rans"]))
if __name__=="__main__": unittest.main()
