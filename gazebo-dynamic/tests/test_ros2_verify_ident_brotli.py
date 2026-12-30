import ast,collections,math,os,unittest
# Distinct case-sensitively; BROTLI-model context-modeled insert-and-copy profile.
# Prefix rule: command crossing k counted in first prefix >= its end position; header labelled separately.
# Eight-context variant parity = literal position index parity. Header unattributed in spectrum shares.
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
 def golomb(seq,order="freq",m_fixed=None,unary_one=False):
  seq=list(seq); n=len(seq); fr=collections.Counter(seq)
  if order=="freq": alpha=sorted(fr,key=lambda v:(-fr[v],v))
  elif order=="asc": alpha=sorted(fr)
  elif order=="fasc": alpha=sorted(fr,key=lambda v:(fr[v],v))
  elif order=="first":
   seen={}
   for i,t in enumerate(seq): seen.setdefault(t,i)
   alpha=sorted(fr,key=lambda v:seen[v])
  else:
   seen={}
   for i,t in enumerate(seq): seen[t]=i
   alpha=sorted(fr,key=lambda v:seen[v])
  rank={v:i for i,v in enumerate(alpha)}
  ranks=[rank[t] for t in seq]
  def length(nn,m):
   q,rem=divmod(nn,m)
   if m==1: return q+1
   b=math.ceil(math.log2(m)); cutoff=(1<<b)-m
   return q+1+(b-1 if rem<cutoff else b)
  def codeword(nn,m):
   q,rem=divmod(nn,m)
   u=("1"*q+"0") if unary_one else ("0"*q+"1")
   if m==1: return u
   b=math.ceil(math.log2(m)); cutoff=(1<<b)-m
   if rem<cutoff: return u+format(rem,"0%db"%(b-1)) if b>1 else u
   return u+format(rem+cutoff,"0%db"%b)
  totals_m={}
  ms=[m_fixed] if m_fixed else range(1,65)
  for m in ms:
   totals_m[m]=sum(fr[v]*length(rank[v],m) for v in fr)
  m_star=min(totals_m,key=lambda m:(totals_m[m],m))
  B=totals_m[m_star]
  lens=[length(r,m_star) for r in ranks]
  # decode check
  bits="".join(codeword(r,m_star) for r in ranks)
  ok=True; pos=0; decoded=[]
  m=m_star
  b=math.ceil(math.log2(m)) if m>1 else 0; cutoff=(1<<b)-m if m>1 else 0
  while pos<len(bits):
   q=0
   stop="0" if unary_one else "1"
   while pos<len(bits) and bits[pos]!=stop: q+=1; pos+=1
   pos+=1
   if m==1: rem=0
   else:
    if b-1>0:
     v=int(bits[pos:pos+b-1] or "0",2)
     if v<cutoff: rem=v; pos+=b-1
     else:
      v2=int(bits[pos:pos+b],2); rem=v2-cutoff; pos+=b
    else:
     v2=int(bits[pos:pos+b],2); rem=v2-cutoff; pos+=b
   decoded.append(q*m+rem)
  ok=(decoded==ranks and pos==len(bits)==B)
  return (m_star,B,rank,alpha,lens,ok,totals_m,codeword,length,ranks)
 m_star0,Bgol0,rank0,alphaG,lens0,gdec_ok,totals_m0,codeword0,length0,ranks0=golomb(x)
 def packmerge(seq,L=10,kind_desc=False,key_desc=False,init_fdesc=False):
  seq=list(seq); n=len(seq); fr=collections.Counter(seq); Vseq=len(fr)
  feasible=Vseq<=(1<<L)
  Luse=L if feasible else math.ceil(math.log2(Vseq)) if Vseq>1 else 1
  if Vseq==0:
   return (feasible,Luse,0,{}, {},True,1.0)
  if Vseq==1:
   v=next(iter(fr)); return (feasible,Luse,n,{v:1},{v:"0"},True,0.5)
  # items: (weight,kind,key,counts dict)
  if init_fdesc:
   symbols=[(fr[v],0,v,{v:1}) for v in sorted(fr,key=lambda v:(-fr[v],v))]
  elif key_desc:
   symbols=[(fr[v],0,tuple(-ord(c) for c in v),{v:1}) for v in fr]
   symbols.sort(key=lambda it:(it[0],it[2]))
  else:
   symbols=sorted(((fr[v],0,v,{v:1}) for v in fr),key=lambda it:(it[0],it[2]))
  sym_list=list(symbols)
  Q=list(symbols)
  for level in range(Luse,1,-1):
   packages=[]
   for i in range(0,len(Q)-1,2):
    a,b=Q[i],Q[i+1]
    counts=dict(a[3])
    for k2,c2 in b[3].items(): counts[k2]=counts.get(k2,0)+c2
    packages.append((a[0]+b[0],1,len(packages),counts))
   if kind_desc:
    Q=sorted(sym_list+packages,key=lambda it:(it[0],-it[1],it[2]))
   else:
    Q=sorted(sym_list+packages,key=lambda it:(it[0],it[1],it[2]))
  lengths={v:0 for v in fr}
  for it in Q[:2*Vseq-2]:
   for v,c in it[3].items(): lengths[v]+=c
  B=sum(fr[v]*lengths[v] for v in fr)
  # canonical codewords
  order=sorted(fr,key=lambda v:(lengths[v],v))
  code={}; cur=0; prev_len=0
  for v in order:
   cur<<=(lengths[v]-prev_len); prev_len=lengths[v]
   code[v]=format(cur,"0%db"%lengths[v]) if lengths[v] else ""
   cur+=1
  kraft=sum(2.0**-lengths[v] for v in fr)
  bits="".join(code[t] for t in seq)
  rev={c:v for v,c in code.items()}
  decoded=[]; pos=0
  maxl=max(lengths.values())
  while pos<len(bits):
   for ll in range(1,maxl+1):
    cand=bits[pos:pos+ll]
    if cand in rev:
     decoded.append(rev[cand]); pos+=ll; break
   else:
    break
  ok=(decoded==seq and pos==len(bits)==B)
  return (feasible,Luse,B,lengths,code,ok,kraft)
 feas0,Luse0,Bpm0,pm_len0,pm_code0,pmdec_ok,kraft0=packmerge(x)
 def gamma_code(n):
  fl=n.bit_length()-1
  return "0"*fl+format(n,"b")
 def delta_code(n):
  fl=n.bit_length()-1
  return gamma_code(fl+1)+format(n-(1<<fl),"0%db"%fl) if fl else gamma_code(1)
 def omega_code(n):
  groups=[]; k=n
  while k>1:
   groups.append(format(k,"b")); k=k.bit_length()-1
  return "".join(reversed(groups))+"0"
 def fib_code(n):
  fibs=[1,2]
  while fibs[-1]<=n: fibs.append(fibs[-1]+fibs[-2])
  bits=[]; rem=n
  for f in reversed(fibs[:-1]):
   if f<=rem: bits.append("1"); rem-=f
   else: bits.append("0")
  return "".join(reversed(bits))+"1"
 def elias(seq,order="freq",shift=1):
  seq=list(seq); n=len(seq); fr=collections.Counter(seq)
  if order=="freq": alpha=sorted(fr,key=lambda v:(-fr[v],v))
  elif order=="asc": alpha=sorted(fr)
  elif order=="fasc": alpha=sorted(fr,key=lambda v:(fr[v],v))
  elif order=="first":
   seen={}
   for i,t in enumerate(seq): seen.setdefault(t,i)
   alpha=sorted(fr,key=lambda v:seen[v])
  else: alpha=sorted(fr,key=lambda v:(-fr[v],v))
  rank={v:i+shift for i,v in enumerate(alpha)}
  totals={}
  for nm,fn in (("gamma",gamma_code),("delta",delta_code),
   ("omega",omega_code),("fib",fib_code)):
   totals[nm]=sum(fr[v]*len(fn(rank[v])) for v in fr)
  totals["unary"]=sum(fr[v]*rank[v] for v in fr)
  # delta decode check
  bits="".join(delta_code(rank[t]) for t in seq)
  inv={rank[v]:v for v in fr}
  decoded=[]; pos=0; ok=True
  while pos<len(bits):
   z=0
   while pos<len(bits) and bits[pos]=="0": z+=1; pos+=1
   if pos>=len(bits): ok=False; break
   pos+=1
   if z==0: fl=0
   else:
    fl=(1<<z)+int(bits[pos:pos+z] or "0",2)-1; pos+=z
   if fl==0: val=1
   else:
    val=(1<<fl)+int(bits[pos:pos+fl] or "0",2); pos+=fl
   decoded.append(inv.get(val))
  ok=ok and decoded==seq and pos==len(bits)==totals["delta"]
  return (totals,rank,alpha,ok)
 totals0,erank0,ealpha0,edec_ok=elias(x)
 Belias0=totals0["delta"]
 import heapq as _hq
 NYT="\x00NYT"
 def build_paths(counts,nyt_w,retain_nyt,alpha_init,distinct):
  leaves=[]
  seq=0
  for v in sorted(counts):
   w=counts[v]+(alpha_init if alpha_init else 0)
   if alpha_init or counts[v]>0:
    leaves.append((w,0,v,seq,v,None,None)); seq+=1
  unseen=any(counts.get(v,0)==0 for v in distinct)
  if alpha_init:
   leaves.append((nyt_w,0,"\uffff",seq,NYT,None,None)); seq+=1
  elif retain_nyt or unseen:
   leaves.append((nyt_w,0,"\uffff",seq,NYT,None,None)); seq+=1
  if not leaves: return {}
  heap=list(leaves); _hq.heapify(heap)
  while len(heap)>1:
   a=_hq.heappop(heap); b=_hq.heappop(heap)
   parent=(a[0]+b[0],max(a[1],b[1])+1,min(a[2],b[2]),seq,None,a,b); seq+=1
   _hq.heappush(heap,parent)
  paths={}
  stack=[(heap[0],"")]
  while stack:
   node,path=stack.pop()
   if node[4] is not None: paths[node[4]]=path
   else:
    stack.append((node[5],path+"0")); stack.append((node[6],path+"1"))
  return paths
 def adhuff(seq,nyt_w=1.0,retain_nyt=False,idx_order="asc",width_plus=False,update_before=False,alpha_init=0.0,decode=False,need_final=False,detail=True):
  seq=list(seq); n=len(seq); distinct=sorted(set(seq)); Vseq=len(distinct)
  didx={v:i for i,v in enumerate(distinct)}
  if idx_order=="asc": idx=dict(didx)
  else:
   seen={}
   for i,t in enumerate(seq): seen.setdefault(t,i)
   idx={v:i for i,v in enumerate(sorted(distinct,key=lambda v:seen[v]))}
  width=math.ceil(math.log2(Vseq+1)) if width_plus else (math.ceil(math.log2(Vseq)) if Vseq>1 else 0)
  counts=[0]*Vseq
  B_acc=[0]
  recs=[]; split={"nyt":0,"idx":0,"rep":0}
  unseen_left=Vseq
  for pos,tok in enumerate(seq):
   ti=didx[tok]; seen_before=counts[ti]>0; cb=counts[ti]
   if update_before:
    if counts[ti]==0: unseen_left-=1
    counts[ti]+=1
   # target-tracking Huffman rebuild: tag 1=tok leaf subtree, 2=NYT
   heap=[]; seq_no=0
   for i in range(Vseq):
    if alpha_init or counts[i]>0:
     heap.append((counts[i]+alpha_init,0,i,seq_no,1 if i==ti else 0)); seq_no+=1
   has_nyt=bool(alpha_init or retain_nyt or unseen_left>0)
   if has_nyt:
    heap.append((nyt_w,0,Vseq,seq_no,2)); seq_no+=1
   _hq.heapify(heap)
   tok_path=""; nyt_path=""; tok_len=0; nyt_len=0
   while len(heap)>1:
    a=_hq.heappop(heap); b=_hq.heappop(heap)
    if detail:
     if a[4]&1: tok_path="0"+tok_path
     if b[4]&1: tok_path="1"+tok_path
     if a[4]&2: nyt_path="0"+nyt_path
     if b[4]&2: nyt_path="1"+nyt_path
    else:
     if (a[4]|b[4])&1: tok_len+=1
     if (a[4]|b[4])&2: nyt_len+=1
    _hq.heappush(heap,(a[0]+b[0],max(a[1],b[1])+1,min(a[2],b[2]),seq_no,a[4]|b[4])); seq_no+=1
   if alpha_init or seen_before or update_before:
    code=tok_path; split["rep"]+=len(code) if detail else tok_len
    if not detail: B_acc[0]+=tok_len
   else:
    fixed=format(idx[tok],"0%db"%width) if width else ""
    code=nyt_path+fixed
    split["nyt"]+=len(nyt_path) if detail else nyt_len
    split["idx"]+=len(fixed) if detail else width
    if not detail: B_acc[0]+=nyt_len+width
   if detail: recs.append((pos+1,tok,seen_before,cb,code))
   if not update_before:
    if counts[ti]==0: unseen_left-=1
    counts[ti]+=1
  B=sum(len(r[4]) for r in recs) if detail else B_acc[0]
  ok=True
  if decode:
   bits="".join(r[4] for r in recs)
   counts2={v:0 for v in distinct}; decoded=[]; pos=0
   inv_idx={i:v for v,i in idx.items()}
   for _ in range(n):
    paths=build_paths(counts2,nyt_w,retain_nyt,alpha_init,distinct)
    rev={p:v for v,p in paths.items()}
    if "" in rev:
     sym=rev[""]
     if sym==NYT:
      if width:
       sym=inv_idx.get(int(bits[pos:pos+width] or "0",2)); pos+=width
      else: sym=distinct[0] if distinct else None
     decoded.append(sym)
     if sym in counts2: counts2[sym]+=1
     continue
    cur=""; sym=None
    while pos<len(bits):
     cur+=bits[pos]; pos+=1
     if cur in rev: sym=rev[cur]; break
    if sym is None: ok=False; break
    if sym==NYT:
     if width:
      sym=inv_idx.get(int(bits[pos:pos+width] or "0",2)); pos+=width
     else: sym=distinct[0] if distinct else None
    decoded.append(sym)
    if sym in counts2: counts2[sym]+=1
   ok=ok and decoded==seq and pos==len(bits)==B
  final_paths={}
  if need_final:
   final_paths=build_paths({v:counts[didx[v]] for v in distinct},nyt_w,retain_nyt,alpha_init,distinct)
  return (B,recs,split,ok,final_paths,counts)
 Bah0,ah_recs,ah_split,ahdec_ok,ah_final_paths,ah_counts=adhuff(x,decode=False,need_final=False,detail=False)
 def lz77(seq,W=64,Lmax=16,min_match=2,no_overlap=False,lazy=False,tie_largest=False,lit_flag=True,gamma_len=False):
  seq=list(seq); n=len(seq); Vseq=len(set(seq))
  lit_charge=(1 if lit_flag else 0)+(math.ceil(math.log2(Vseq)) if Vseq>1 else 0)
  dist_bits=math.ceil(math.log2(W)) if W>1 else 0
  len_bits=math.ceil(math.log2(Lmax-1)) if Lmax>2 else 1
  def best(i):
   best_ell=0; best_d=0
   maxd=min(W,i)
   for d in range(1,maxd+1):
    cap=min(Lmax,n-i)
    if no_overlap: cap=min(cap,d)
    ell=0
    while ell<cap and seq[i+ell]==seq[i-d+ell]: ell+=1
    if ell>best_ell or (tie_largest and ell==best_ell and ell>0):
     best_ell=ell; best_d=d
   return best_ell,best_d
  tokens=[]; i=0
  while i<n:
   ell,d=best(i)
   if lazy and ell>=min_match and i+1<n:
    ell_next,_=best(i+1)
    if ell_next>ell:
     tokens.append((i,"lit",seq[i],1,lit_charge)); i+=1; continue
   if ell>=min_match:
    charge=1+dist_bits+(len(gamma_code(ell-1)) if gamma_len else len_bits)
    tokens.append((i,"match",d,ell,charge)); i+=ell
   else:
    tokens.append((i,"lit",seq[i],1,lit_charge)); i+=1
  B=sum(t[4] for t in tokens)
  # decode
  out=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": out.append(val)
   else:
    for _ in range(ell): out.append(out[-val])
  ok=(out==seq and sum(t[3] for t in tokens)==n)
  return (B,tokens,ok)
 Blz770,lz77_tokens,lz77dec_ok=lz77(x)
 def lzw(seq,order=None,cap=None,reset=False,offset=0,max_phrase=None,width_mode="dyn"):
  seq=list(seq); n=len(seq)
  syms=sorted(set(seq)) if order is None else order
  Vseq=len(syms)
  dictionary={(s,):i for i,s in enumerate(syms)}
  next_code=Vseq
  emissions=[]; additions=[]
  def width(code,nc):
   if width_mode=="value": return max(1,code.bit_length())
   if Vseq<=1: return 1
   return max(1,math.ceil(math.log2(max(2,nc+offset))))
  if n:
   w=(seq[0],); start=0
   for i in range(1,n):
    c=seq[i]
    if max_phrase is not None and len(w)>=max_phrase:
     code=dictionary[w]+offset
     emissions.append((start,code,w,width(code,next_code),next_code))
     if cap is None or next_code<cap:
      dictionary[w+(c,)]=next_code; additions.append((next_code,w+(c,),len(emissions))); next_code+=1
     start=i; w=(c,); continue
    if w+(c,) in dictionary:
     w=w+(c,)
    else:
     code=dictionary[w]+offset
     emissions.append((start,code,w,width(code,next_code),next_code))
     if reset and cap is not None and next_code>=cap:
      dictionary={(s,):j for j,s in enumerate(syms)}; next_code=Vseq
      w=(c,); start=i
     else:
      if cap is None or next_code<cap:
       dictionary[w+(c,)]=next_code; additions.append((next_code,w+(c,),len(emissions))); next_code+=1
      w=(c,); start=i
   code=dictionary[w]+offset
   emissions.append((start,code,w,width(code,next_code),next_code))
  if width_mode=="fixed_final":
   fw=math.ceil(math.log2(max(2,next_code)))
   emissions=[(a,b,c,fw,e) for a,b,c,d,e in emissions]
  elif width_mode=="fixed_initial":
   fw=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
   emissions=[(a,b,c,fw,e) for a,b,c,d,e in emissions]
  B=sum(e[3] for e in emissions)
  # standard decode from codes alone (initial dictionary; reset/cap variants use same code stream semantics approx: decode with matching cap/reset)
  rev={i:(s,) for i,s in enumerate(syms)}
  dnext=Vseq; out=[]; prev=None; kwk=0
  for start,code,phrase,wd,nc in emissions:
   dc=code-offset
   if prev is None:
    cur=rev[dc]
   elif dc in rev:
    cur=rev[dc]
   elif dc==dnext:
    cur=prev+(prev[0],); kwk+=1
   else:
    cur=()
   out.extend(cur)
   if prev is not None:
    if reset and cap is not None and dnext>=cap:
     rev={i:(s,) for i,s in enumerate(syms)}; dnext=Vseq
    elif cap is None or dnext<cap:
     rev[dnext]=prev+(cur[0],); dnext+=1
   prev=cur
  ok=(out==seq and sum(len(e[2]) for e in emissions)==n)
  return (B,emissions,additions,next_code,ok,kwk,dnext)
 Blzw0,lzw_emissions,lzw_additions,lzw_next,lzwdec_ok,lzw_kwk,lzw_dec_next=lzw(x)
 Blzss0,lzss_tokens,lzssdec_ok=lz77(x)
 def pm_lengths(freqs,max_len):
  # freqs: list in alphabet order; returns lengths list
  used=[i for i,f in enumerate(freqs) if f>0]
  lengths=[0]*len(freqs)
  if not used: return lengths
  if len(used)==1:
   lengths[used[0]]=1; return lengths
  symbols=sorted(((freqs[i],0,i,{i:1}) for i in used),key=lambda it:(it[0],it[2]))
  sym_list=list(symbols); Q=list(symbols)
  for level in range(max_len,1,-1):
   packages=[]
   for i in range(0,len(Q)-1,2):
    a,b=Q[i],Q[i+1]
    counts=dict(a[3])
    for k2,c2 in b[3].items(): counts[k2]=counts.get(k2,0)+c2
    packages.append((a[0]+b[0],1,len(packages),counts))
   Q=sorted(sym_list+packages,key=lambda it:(it[0],it[1],it[2]))
  for it in Q[:2*len(used)-2]:
   for v,c in it[3].items(): lengths[v]+=c
  return lengths
 def deflate(seq,W=64,Lmax=16,min_match=2,no_overlap=False,lazy=False,tie_largest=False,header_mode="primary",entry_width=4,max_len=15,fixed_ll=False,fixed_dist=False,combined=False):
  seq=list(seq); n=len(seq)
  _,tokens,_ok=lz77(seq,W=W,Lmax=Lmax,min_match=min_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest)
  syms=sorted(set(seq)); Vseq=len(syms)
  len_syms=list(range(min_match,Lmax+1))
  ll_index={s:i for i,s in enumerate(syms)}
  for j,l in enumerate(len_syms): ll_index[("len",l)]=Vseq+j
  eob_idx=Vseq+len(len_syms)
  ll_freq=[0]*(eob_idx+1)
  dist_freq=[0]*W
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": ll_freq[ll_index[val]]+=1
   else:
    ll_freq[ll_index[("len",ell)]]+=1
    dist_freq[val-1]+=1
  ll_freq[eob_idx]=1
  if combined:
   all_freq=ll_freq+dist_freq
   all_len=pm_lengths(all_freq,max_len)
   ll_len=all_len[:len(ll_freq)]; dist_len=all_len[len(ll_freq):]
   header=3+4*len(all_freq)
  else:
   if fixed_ll:
    fw=math.ceil(math.log2(Vseq+16)) if Vseq+16>1 else 1
    ll_len=[fw]*len(ll_freq)
   else:
    ll_len=pm_lengths(ll_freq,max_len)
   if fixed_dist:
    dist_len=[6]*W
   else:
    dist_len=pm_lengths(dist_freq,max_len)
   if header_mode=="none": header=0
   elif header_mode=="3only": header=3
   else: header=3+entry_width*len(ll_freq)+entry_width*W
  payload=ll_len[eob_idx]
  tok_charges=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit":
    c=ll_len[ll_index[val]]; tok_charges.append((c,0))
   else:
    c1=ll_len[ll_index[("len",ell)]]; c2=dist_len[val-1]
    tok_charges.append((c1,c2)); c=c1+c2
   payload+=c
  # decode: expand tokens
  out=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": out.append(val)
   else:
    for _ in range(ell): out.append(out[-val])
  ok=(out==seq)
  return (header+payload,header,payload,tokens,tok_charges,ll_freq,ll_len,dist_freq,dist_len,ok,syms,len_syms)
 Bdef0,def_header0,def_payload0,def_tokens0,def_charges0,def_llf0,def_lll0,def_df0,def_dl0,def_ok0,def_syms0,def_ls0=deflate(x)
 def brotli(seq,W=128,Lmax=24,min_match=2,no_overlap=False,lazy=False,tie_largest=False,contexts=4,ring_size=4,entry_width=4,header_excluded=False,max_len=15):
  seq=list(seq); n=len(seq)
  _,tokens,_ok=lz77(seq,W=W,Lmax=Lmax,min_match=min_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest)
  syms=sorted(set(seq)); Vseq=len(syms)
  sym_index={s:i for i,s in enumerate(syms)}
  # commands: list of (start, literals[(pos,sym,ctx)], L, D)
  commands=[]; pending=[]
  first_literal=[True]
  def ctx_of(pos):
   if contexts==1: return 0
   if first_literal[0]:
    base=0
    if contexts==8: return 2*base+(pos%2)
    return 0
   prev=seq[pos-1] if pos>0 else ""
   if contexts==3:
    return 1 if (prev.startswith("_") or (prev and prev[0].isupper())) else 2
   if prev.startswith("_"): base=1
   elif prev and prev[0].isupper(): base=2
   else: base=3
   if contexts==8: return 2*base+(pos%2)
   return base
  for start,kind,val,ell,charge in tokens:
   if kind=="lit":
    pending.append((start,val,ctx_of(start)))
    first_literal[0]=False
   else:
    commands.append((pending[0][0] if pending else start,pending,ell,val))
    pending=[]
  if pending:
   commands.append((pending[0][0],pending,0,0))
  nctx=contexts
  lit_freq=[[0]*Vseq for _ in range(nctx)]
  for cstart,lits,L,D in commands:
   for pos,sym,ctx in lits: lit_freq[ctx][sym_index[sym]]+=1
  lit_len=[pm_lengths(lit_freq[c],max_len) for c in range(nctx)]
  cmd_pairs=sorted(set((len(lits),L) for cstart,lits,L,D in commands))
  cmd_index={p:i for i,p in enumerate(cmd_pairs)}
  cmd_freq=[0]*(len(cmd_pairs)+1)
  for cstart,lits,L,D in commands: cmd_freq[cmd_index[(len(lits),L)]]+=1
  cmd_freq[-1]=1
  cmd_len=pm_lengths(cmd_freq,max_len)
  # distance ring coding
  ring=[]; dist_syms=[]
  for cstart,lits,L,D in commands:
   if L==0: dist_syms.append(None); continue
   if ring_size and D in ring:
    dist_syms.append(("S",ring.index(D)))
   else:
    dist_syms.append(("D",D))
   if ring_size:
    ring=[D]+[r for r in ring if r!=D]
    ring=ring[:ring_size]
  dist_alpha=ring_size+W
  dist_freq=[0]*dist_alpha
  for ds in dist_syms:
   if ds is None: continue
   idx=ds[1] if ds[0]=="S" else ring_size+ds[1]-1
   dist_freq[idx]+=1
  dist_len=pm_lengths(dist_freq,max_len)
  header=0 if header_excluded else 6+2+entry_width*(nctx*Vseq+len(cmd_freq)+dist_alpha)+10*(len(cmd_freq)-1)
  payload=cmd_len[-1]
  cmd_charges=[]
  for (cstart,lits,L,D),ds in zip(commands,dist_syms):
   lit_charge=sum(lit_len[ctx][sym_index[sym]] for pos,sym,ctx in lits)
   cmd_charge=cmd_len[cmd_index[(len(lits),L)]]
   dist_charge=0
   if ds is not None:
    idx=ds[1] if ds[0]=="S" else ring_size+ds[1]-1
    dist_charge=dist_len[idx]
   cmd_charges.append((lit_charge,cmd_charge,dist_charge))
   payload+=lit_charge+cmd_charge+dist_charge
  out=[]
  for cstart,lits,L,D in commands:
   for pos,sym,ctx in lits: out.append(sym)
   for _ in range(L): out.append(out[-D])
  ok=(out==seq)
  return (header+payload,header,payload,commands,cmd_charges,lit_freq,lit_len,cmd_pairs,cmd_freq,cmd_len,dist_freq,dist_len,dist_syms,ok,syms,tokens,ring)
 Blz0,def_header,def_payload,br_commands,br_charges,br_lit_freq,br_lit_len,br_cmd_pairs,br_cmd_freq,br_cmd_len,br_dist_freq,br_dist_len,br_dist_syms,lzdec_ok,def_syms,lz_tokens,br_ring=brotli(x)
 base=Blz0/N if N else 0.0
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
 lits=[t for t in lz_tokens if t[1]=="lit"]
 matches=[t for t in lz_tokens if t[1]=="match"]
 covered_match=sum(t[3] for t in matches)
 alloc=[0.0]*N
 for (cstart,clits,L,D),(lc,cc,dc) in zip(br_commands,br_charges):
  for pos,sym,ctx in clits: alloc[pos]=br_lit_len[ctx][def_syms.index(sym)]
  if L:
   cstart_copy=cstart+len(clits)
   for j in range(cstart_copy,cstart_copy+L): alloc[j]=(cc+dc)/L
 ideal=alloc
 lit_counts=collections.Counter(t[2] for t in lits)
 match_cov=collections.Counter()
 tok_cover=collections.Counter()
 for start,kind,val,ell,charge in lz_tokens:
  for t in set(x[start:start+ell]): tok_cover[t]+=1
  if kind=="match":
   for j in range(start,start+ell): match_cov[x[j]]+=1
 alloc_sym=collections.Counter()
 for j in range(N): alloc_sym[x[j]]+=alloc[j]
 first_pos={}
 for i,t in enumerate(x): first_pos.setdefault(t,i+1)
 # literal-only model: no copies
 _lo=brotli(x,min_match=N+1) if N else brotli(x)
 lit_only=_lo[0]
 stored=6+32+8*N
 def kraft(lengths): return sum(2.0**-l for l in lengths if l>0)
 def wmean(freqs,lengths):
  tot=sum(freqs)
  return sum(f*l for f,l in zip(freqs,lengths))/tot if tot else 0.0
 short_count=sum(1 for ds in br_dist_syms if ds and ds[0]=="S")
 explicit_count=sum(1 for ds in br_dist_syms if ds and ds[0]=="D")
 ctx_counts=[sum(br_lit_freq[c]) for c in range(4)]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  def_header,def_payload,def_header/Blz0 if Blz0 else 0.0,
  def_payload/Blz0 if Blz0 else 0.0,def_payload/N if N else 0.0,
  len(br_commands),sum(len(c[1]) for c in br_commands),
  sum(1 for c in br_commands if c[2]>0),
  len(lits),len(matches),len(lits),covered_match,
  short_count,short_count/(short_count+explicit_count) if short_count+explicit_count else 0.0,
  explicit_count,explicit_count/(short_count+explicit_count) if short_count+explicit_count else 0.0,
  kraft(br_cmd_len),kraft(br_dist_len),
  wmean(br_cmd_freq,br_cmd_len),wmean(br_dist_freq,br_dist_len),
  N*fixed,N*fixed-Blz0,lit_only,lit_only-Blz0,stored,stored-Blz0,8*N,8*N-Blz0,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N,
  Bdmc0/N if N else 0.0,len(states0),Brans0/N if N else 0.0,E0,
  Btans0/N if N else 0.0,Et0,Bgol0/N if N else 0.0,m_star0,
  Bpm0/N if N else 0.0,Belias0/N if N else 0.0,
  totals0["gamma"]/N if N else 0.0,totals0["omega"]/N if N else 0.0,
  Bah0/N if N else 0.0,Blz770/N if N else 0.0,Blzw0/N if N else 0.0,
  Blzss0/N if N else 0.0,Bdef0/N if N else 0.0))
 totals=(Bdef0,Blzss0,Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
 comp_rows=[tuple(r12(v) for v in (Blz0-Tx,Blz0/Tx if Tx else 0.0,Tx-Blz0)) for Tx in totals]
 def dist_counts(vals):
  out=[]
  for l in sorted(set(vals)):
   c=sum(1 for v in vals if v==l)
   out.append((l,c,r12(c/len(vals)) if vals else 0.0))
  return out
 def ctx_top(c,reverse=True):
  items=[(def_syms[i],br_lit_freq[c][i],br_lit_len[c][i]) for i in range(V) if br_lit_freq[c][i]>0]
  items.sort(key=lambda t:(-t[1],t[0])) if reverse else items.sort(key=lambda t:(t[1],t[0]))
  return items[:10]
 cmd_table=[(p,br_cmd_freq[i],br_cmd_len[i]) for i,p in enumerate(br_cmd_pairs)]
 dist_table=[(i,br_dist_freq[i],br_dist_len[i]) for i in range(len(br_dist_freq)) if br_dist_freq[i]>0]
 dist=(dist_counts([len(c[1]) for c in br_commands]),
  dist_counts([c[2] for c in br_commands if c[2]>0]),
  dist_counts([c[3] for c in br_commands if c[2]>0]),
  stats([len(c[1]) for c in br_commands]),
  stats([c[2] for c in br_commands if c[2]>0]),
  stats([c[3] for c in br_commands if c[2]>0]),
  tuple(ctx_counts),tuple(r12(c/len(lits)) if lits else 0.0 for c in ctx_counts),
  [(dist_counts(br_lit_len[c]),r12(kraft(br_lit_len[c])),r12(wmean(br_lit_freq[c],br_lit_len[c]))) for c in range(4)],
  dist_counts(br_cmd_len),dist_counts(br_dist_len),
  cmd_table,dist_table,
  [ctx_top(c) for c in range(4)],[ctx_top(c,False) for c in range(4)],
  tuple(br_ring),lzdec_ok)
 cum=0; tok_rows=[]
 for idx,((cstart,clits,L,D),(lc,cc,dc)) in enumerate(zip(br_commands,br_charges)):
  cum+=lc+cc+dc
  tok_rows.append((idx+1,cstart+1,len(clits),L,D,tuple(ctx for pos,sym,ctx in clits),cc,dc,lc,cum))
 cw_top=tok_rows[:10]; cw_bot=tok_rows[-10:]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  inside=[(c,ch) for c,ch in zip(br_commands,br_charges) if c[0]+len(c[1])+c[2]<=k]
  payk=sum(sum(ch) for c,ch in inside)
  row=[k,len(inside),payk,payk/k if k else 0.0,(def_header+payk)/k if k else 0.0]
  row+=[payk/k-prev,(payk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=payk/k
 merges=pref
 def var_row(seq,**kw):
  out=brotli(seq,**kw)
  B2,header,payload,commands=out[0],out[1],out[2],out[3]
  ok2=out[13]
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,header,payload,len(commands),
   sum(len(c[1]) for c in commands),sum(1 for c in commands if c[2]>0),
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,W=32),var_row(x,W=64),var_row(x,W=256),
  var_row(x,Lmax=8),var_row(x,Lmax=16),var_row(x,Lmax=32),
  var_row(x,min_match=3),var_row(x,min_match=4),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),
  var_row(x,contexts=1),var_row(x,contexts=3),var_row(x,contexts=8),
  var_row(x,ring_size=0),var_row(x,ring_size=2),var_row(x,ring_size=8),
  var_row(x,entry_width=3),var_row(x,entry_width=5),
  var_row(x,header_excluded=True),
  var_row(x,max_len=10),var_row(x,max_len=64),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(3)),var_row(capped(5)),
  var_row(x[:N//2]),var_row(x[N//2:]),
  var_row(x[::2]),var_row(x[1::2])]
 dd=[]
 grids=[]
 neigh=()
 sens=[]
 hap_ids=sorted(v for v,f in freq.items() if f==1)
 if hap_ids:
  seqs=[[t for t in x if t!=hap_ids[0]]]
 else: seqs=[list(x)]
 seqs.append([t for t in x for _ in range(2 if freq[t]==1 else 1)])
 for seq2 in seqs:
  out=brotli(seq2); B2=out[0]
  n2=len(seq2)
  sens.append(tuple(r12(v) for v in (B2/n2 if n2 else 0.0,
   (B2/n2-base) if n2 else 0.0,(B2/n2)/base if n2 and base else 0.0)))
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
 ent_comps=[(Bdef0/N)*math.log(2),(Blzss0/N)*math.log(2),(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   r12(ib/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib/sum(ideal) if ideal else 0.0)),r12(ib/(k*obs)) if obs else 0.0,r12(sum(first_pos[v] for v in ids_k)/len(ids_k)) if ids_k else 0.0,r12(sum(alloc[i] for i in range(N) if x[i] in ids_k)/(k*obs)) if obs else 0.0))
  _cum_cov[0]+=ib/sum(ideal) if ideal else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(ideal[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib_g/sum(ideal) if ideal else 0.0)),r12(ib_g/gttok) if gttok else 0.0,r12(sum(first_pos[v] for v in ids_g)/len(ids_g)) if ids_g else 0.0,r12(sum(alloc[i] for i in range(N) if x[i] in ids_g)/gttok) if gttok else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   out=brotli(seq2); B2=out[0]
   return Hb2,B2/N2 if N2 else 0.0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(tok_cover.get(v,0),match_cov.get(v,0),r12(alloc_sym[v]),r12(alloc_sym[v]/Blz0) if Blz0 else 0.0),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt)))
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 4327, 12.154494382022, 6.090608610299, 2.00440688357, 0.498900701348, 2168.256665266521, 2462, 1865, 0.568985440259, 0.431014559741, 5.238764044944, 45, 249, 44, 249, 44, 249, 107, 8, 0.181818181818, 36, 0.818181818182, 1.0, 1.0, 4.326086956522, 4.727272727273, 2492, -1835, 4205, -122, 2886, -1441, 2848, -1479, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14, 6.134831460674, 269, 6.095505617978, 2158, 6.193820224719, 19, 6.112359550562, 7.738764044944, 7.938202247191, 8.696629213483, 7.72191011236, 6.983146067416, 6.935393258427, 6.983146067416, 7.676966292135), [(1594, 1.583241858763, -1594), (1841, 1.740547063556, -1841), (1858, 1.752531389226, -1858), (1841, 1.740547063556, -1841), (1578, 1.57402691888, -1578), (1572, 1.570598911071, -1572), (1501, 1.531139419674, -1501), (1231, 1.397609819121, -1231), (2151, 1.988511029412, -2151), (2122, 1.962358276644, -2122), (2151.0, 1.988511029412, -2151.0), (2005, 1.863479758829, -2005), (1835, 1.736356340289, -1835), (1479, 1.519311797753, -1479), (2168.256665266521, 2.00440688357, -2168.256665266521), (2166.256665266521, 2.002551589744, -2166.256665266521), (2157, 1.99400921659, -2157), (2143, 1.981227106227, -2143), (1731.897430020558, 1.667371475045, -1731.897430020558), (1719, 1.659125766871, -1719), (2090.325943202782, 1.93456886883, -2090.325943202782), (1955.469905686912, 1.824560443224, -1955.469905686912), (2190.198425932584, 2.024989148507, -2190.198425932584), (1507, 1.534397163121, -1507)], ([(0, 6, 0.133333333333), (1, 11, 0.244444444444), (2, 3, 0.066666666667), (3, 6, 0.133333333333), (4, 2, 0.044444444444), (5, 1, 0.022222222222), (6, 2, 0.044444444444), (7, 3, 0.066666666667), (8, 2, 0.044444444444), (10, 1, 0.022222222222), (11, 3, 0.066666666667), (13, 1, 0.022222222222), (17, 1, 0.022222222222), (18, 2, 0.044444444444), (43, 1, 0.022222222222)], [(2, 27, 0.613636363636), (3, 15, 0.340909090909), (4, 2, 0.045454545455)], [(1, 1, 0.022727272727), (2, 4, 0.090909090909), (3, 3, 0.068181818182), (4, 2, 0.045454545455), (5, 1, 0.022727272727), (7, 2, 0.045454545455), (9, 1, 0.022727272727), (10, 1, 0.022727272727), (11, 1, 0.022727272727), (17, 5, 0.113636363636), (19, 2, 0.045454545455), (21, 2, 0.045454545455), (22, 1, 0.022727272727), (24, 4, 0.090909090909), (32, 1, 0.022727272727), (34, 1, 0.022727272727), (35, 1, 0.022727272727), (37, 2, 0.045454545455), (39, 1, 0.022727272727), (42, 1, 0.022727272727), (43, 1, 0.022727272727), (44, 1, 0.022727272727), (50, 1, 0.022727272727), (51, 1, 0.022727272727), (62, 1, 0.022727272727), (68, 1, 0.022727272727), (100, 1, 0.022727272727)], (5.533333333333, 3.0, 7.485096303099, 0, 43), (2.431818181818, 2.0, 0.579879582826, 2, 4), (23.454545454545, 19.0, 20.733651331125, 1, 100), (1, 4, 30, 214), (0.004016064257, 0.016064257028, 0.120481927711, 0.859437751004), [([(0, 99, 0.99), (1, 1, 0.01)], 0.5, 1.0), ([(0, 96, 0.96), (2, 4, 0.04)], 1.0, 2.0), ([(0, 72, 0.72), (4, 4, 0.04), (5, 24, 0.24)], 1.0, 4.8), ([(0, 10, 0.1), (4, 2, 0.02), (5, 8, 0.08), (6, 17, 0.17), (7, 29, 0.29), (8, 34, 0.34)], 1.0, 6.098130841121)], [(3, 2, 0.083333333333), (4, 5, 0.208333333333), (5, 11, 0.458333333333), (6, 6, 0.25)], [(0, 102, 0.772727272727), (3, 1, 0.007575757576), (4, 1, 0.007575757576), (5, 24, 0.181818181818), (6, 4, 0.030303030303)], [((0, 2), 3, 4), ((0, 3), 2, 5), ((0, 4), 1, 6), ((1, 2), 6, 3), ((1, 3), 5, 3), ((2, 2), 2, 5), ((2, 3), 1, 6), ((3, 2), 3, 4), ((3, 3), 3, 4), ((4, 2), 1, 6), ((4, 3), 1, 6), ((5, 3), 1, 6), ((6, 0), 1, 6), ((6, 3), 1, 5), ((7, 2), 3, 4), ((8, 2), 1, 5), ((8, 4), 1, 5), ((10, 2), 1, 5), ((11, 2), 3, 4), ((13, 2), 1, 5), ((17, 3), 1, 5), ((18, 2), 2, 5), ((43, 2), 1, 5)], [(0, 6, 3), (1, 1, 6), (3, 1, 6), (4, 1, 6), (5, 4, 4), (6, 2, 5), (7, 1, 6), (8, 1, 5), (10, 2, 5), (12, 1, 5), (13, 1, 5), (14, 1, 5), (20, 2, 5), (22, 1, 5), (24, 2, 5), (25, 1, 5), (27, 2, 5), (35, 1, 5), (37, 1, 5), (38, 1, 5), (40, 2, 5), (42, 1, 5), (45, 1, 5), (46, 1, 5), (47, 1, 5), (53, 1, 5), (54, 1, 5), (65, 1, 5), (71, 1, 5), (103, 1, 5)], [[('EXPECTED_SUBSCRIBE', 1, 1)], [('add_argument', 1, 2), ('check', 1, 2), ('exit', 1, 2), ('help', 1, 2)], [('REQUIRED', 2, 4), ('main', 2, 4), ('EXPECTED_PUBLISH', 1, 5), ('EXPECTED_SUBSCRIBE', 1, 5), ('JSONDecodeError', 1, 5), ('ROS2_ARTIFACT_NAMES', 1, 5), ('ROS2_ARTIFACT_SUFFIXES', 1, 5), ('__file__', 1, 5), ('any', 1, 5), ('append', 1, 5)], [('rel', 14, 4), ('errors', 13, 4), ('root', 7, 5), ('path', 6, 5), ('str', 6, 5), ('warnings', 6, 5), ('Path', 5, 5), ('REQUIRED', 5, 5), ('print', 5, 5), ('sorted', 5, 5)]], [[('EXPECTED_SUBSCRIBE', 1, 1)], [('add_argument', 1, 2), ('check', 1, 2), ('exit', 1, 2), ('help', 1, 2)], [('EXPECTED_PUBLISH', 1, 5), ('EXPECTED_SUBSCRIBE', 1, 5), ('JSONDecodeError', 1, 5), ('ROS2_ARTIFACT_NAMES', 1, 5), ('ROS2_ARTIFACT_SUFFIXES', 1, 5), ('__file__', 1, 5), ('any', 1, 5), ('append', 1, 5), ('argparse', 1, 5), ('default', 1, 5)], [('ArgumentParser', 1, 8), ('OSError', 1, 8), ('ROS2_ARTIFACT_NAMES', 1, 8), ('ROS2_ARTIFACT_SUFFIXES', 1, 8), ('TemporaryDirectory', 1, 8), ('_', 1, 8), ('__doc__', 1, 8), ('__name__', 1, 8), ('action', 1, 8), ('copyfile', 1, 8)]], (51, 5, 10, 21), True), [(1, 1, 18, 2, 11, (0, 2, 2, 2, 2, 2, 2, 3, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3), 5, 5, 88, 98), (2, 21, 3, 2, 2, (2, 3, 3), 4, 4, 16, 122), (3, 26, 1, 2, 3, (3,), 3, 5, 4, 134), (4, 29, 1, 2, 3, (3,), 3, 3, 5, 145), (5, 32, 3, 2, 21, (3, 3, 2), 4, 5, 14, 168), (6, 37, 7, 2, 37, (3, 3, 3, 3, 3, 3, 3), 4, 5, 34, 211), (7, 46, 8, 2, 17, (3, 2, 3, 3, 3, 3, 3, 3), 5, 5, 54, 275), (8, 56, 5, 3, 17, (3, 3, 3, 3, 2), 6, 3, 28, 312), (9, 64, 1, 3, 17, (2,), 3, 3, 5, 323), (10, 68, 3, 3, 17, (3, 3, 3), 4, 3, 20, 350)], [(36, 282, 1, 2, 34, (3,), 3, 5, 6, 1459), (37, 285, 0, 3, 32, (), 5, 5, 0, 1469), (38, 288, 4, 3, 24, (3, 3, 3, 3), 6, 5, 24, 1504), (39, 295, 1, 3, 24, (3,), 3, 3, 6, 1516), (40, 299, 0, 2, 62, (), 4, 5, 0, 1525), (41, 301, 0, 2, 21, (), 4, 5, 0, 1534), (42, 303, 18, 2, 10, (3, 3, 3, 3, 3, 2, 3, 3, 1, 3, 3, 3, 2, 3, 3, 3, 2, 1), 5, 5, 108, 1652), (43, 323, 13, 2, 5, (3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3), 5, 5, 81, 1743), (44, 338, 11, 2, 51, (3, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3), 4, 5, 66, 1818), (45, 351, 6, 0, 0, (3, 3, 3, 1, 3, 3), 6, 0, 36, 1860)], (), (), [(1, 0, 0, 0.0, 2462.0, 0.0, 0.0), (2, 0, 0, 0.0, 1231.0, 0.0, 0.0), (4, 0, 0, 0.0, 615.5, 0.0, 0.0), (8, 0, 0, 0.0, 307.75, 0.0, 0.0), (16, 0, 0, 0.0, 153.875, 0.0, 0.0), (32, 4, 145, 4.53125, 81.46875, 4.53125, 0.0), (64, 8, 312, 4.875, 43.34375, 0.34375, 1.075862068966), (128, 20, 630, 4.921875, 24.15625, 0.046875, 1.009615384615), (256, 32, 1272, 4.96875, 14.5859375, 0.046875, 1.009523809524), (356, 45, 1860, 5.224719101124, 12.140449438202, 0.255969101124, 1.051515793937)], [(10.994382022472, 2036, 1878, 32, 277, 31, -1.160112359551, 0.90455280795, 1), (11.491573033708, 2220, 1871, 43, 253, 42, -0.662921348315, 0.9454587474, 1), (13.573033707865, 2960, 1872, 55, 229, 54, 1.418539325843, 1.116709036284, 1), (12.154494382022, 2462, 1865, 45, 249, 44, 0.0, 1.0, 1), (12.154494382022, 2462, 1865, 45, 249, 44, 0.0, 1.0, 1), (12.154494382022, 2462, 1865, 45, 249, 44, 0.0, 1.0, 1), (11.893258426966, 2350, 1884, 19, 300, 18, -0.261235955056, 0.978507048764, 1), (11.800561797753, 2182, 2019, 3, 348, 2, -0.35393258427, 0.97088051768, 1), (12.134831460674, 2448, 1872, 45, 252, 44, -0.019662921348, 0.998382250982, 1), (12.185393258427, 2476, 1862, 44, 250, 43, 0.030898876404, 1.002542177028, 1), (12.182584269663, 2462, 1875, 45, 249, 44, 0.02808988764, 1.002311070025, 1), (9.078651685393, 1262, 1970, 45, 249, 44, -3.075842696629, 0.746937832216, 1), (11.081460674157, 2062, 1883, 45, 249, 44, -1.073033707865, 0.911717125029, 1), (16.351123595506, 4062, 1759, 45, 249, 44, 4.196629213483, 1.345273861798, 1), (12.089887640449, 2446, 1858, 45, 249, 44, -0.064606741573, 0.994684538942, 1), (12.126404494382, 2454, 1863, 45, 249, 44, -0.02808988764, 0.997688929975, 1), (12.216292134831, 2478, 1871, 45, 249, 44, 0.061797752809, 1.005084354056, 1), (10.592696629213, 1906, 1865, 45, 249, 44, -1.561797752809, 0.871504506587, 1), (13.716292134831, 3018, 1865, 45, 249, 44, 1.561797752809, 1.128495493413, 1), (5.238764044944, 0, 1865, 45, 249, 44, -6.915730337079, 0.431014559741, 1), (12.154494382022, 2462, 1865, 45, 249, 44, 0.0, 1.0, 1), (12.154494382022, 2462, 1865, 45, 249, 44, 0.0, 1.0, 1), (12.303370786517, 2490, 1890, 44, 250, 43, 0.148876404494, 1.012248671135, 1), (10.584269662921, 1994, 1774, 59, 220, 58, -1.570224719101, 0.870811185579, 1), (10.802469135802, 1908, 1592, 51, 204, 50, -1.35202524622, 0.888763349283, 1), (10.584269662921, 1994, 1774, 59, 220, 58, -1.570224719101, 0.870811185579, 1), (11.207865168539, 2520, 1470, 59, 161, 58, -0.946629213483, 0.922116940143, 1), (11.730337078652, 2478, 1698, 60, 196, 59, -0.424157303371, 0.965102842616, 1), (12.016853932584, 2464, 1814, 55, 224, 54, -0.137640449438, 0.988675756875, 1), (13.061797752809, 1536, 789, 26, 116, 26, 0.907303370787, 1.074647561821, 1), (15.252808988764, 1838, 877, 18, 137, 17, 3.098314606742, 1.254911023804, 1), (15.85393258427, 1908, 914, 16, 146, 15, 3.699438202247, 1.304367922348, 1), (15.589887640449, 1834, 941, 9, 160, 8, 3.435393258427, 1.282643864109, 1)], 0.5979897507806657, [], [(12.166197183099, 0.011702801076, 1.000962837343), (11.835051546392, -0.319442835631, 0.973718130463)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (5.321267540647, 4.840348008067, 4.807248283153, 4.840348008067, 5.352420222919, 5.364102478771, 5.502342506355, 6.028044019701, 4.236764789041, 4.293229025659, 13.169796430639, 4.225082533188, 1495.811615648362, 4.252341130177, 186.456591570625, 5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(1.613080520412, 1.266014331591, -4.477528089888, 0.631615437948, 21.597978897542), (0.919260295692, 1.151595912307, -5.171348314607, 0.57453200832, 12.308229016769), (0.871507486704, 1.143720960373, -5.219101123596, 0.570603189277, 11.668853518902), (0.919260295692, 1.151595912307, -5.171348314607, 0.57453200832, 12.308229016769), (1.658024340636, 1.273426051059, -4.432584269663, 0.635313149988, 22.199744072005), (1.674878273221, 1.27620544586, -4.415730337079, 0.636699792004, 22.425406012429), (1.874316475468, 1.309094950998, -4.216292134831, 0.653108389184, 25.095738974108), (2.63274344176, 1.434167717017, -3.457865168539, 0.715507279871, 35.250526293172), (0.048473778839, 1.007993847619, -6.042134831461, 0.502888837532, 0.649028761547), (0.129934452996, 1.021427589154, -5.960674157303, 0.509590940606, 1.739728140262), (12.936114228277, 3.133304405007, 6.845505617978, 1.563207765195, 173.205192538823), (0.031619846254, 1.005214452819, -6.058988764045, 0.501502195517, 0.423366821124), (2151.936114228277, 355.877416105537, 2145.845505617977, 177.547492489022, 28812.864699464484), (0.070945688951, 1.011699707353, -6.019662921348, 0.504737693552, 0.949911348779), (262.936114228277, 44.360993944573, 256.845505617978, 22.131730991449, 3520.523975489461), (1.225728188893, 1.202135764926, -4.864880421406, 0.599746376237, 16.411611957897), (7.936114228277, 2.308750614216, 1.845505617978, 1.15183730067, 106.25881687981), (1.261956924906, 1.208110273249, -4.828651685393, 0.60272706263, 16.896688472049), (-5.148155434645, 0.151013784156, -11.238764044944, 0.075340882829, -68.930069535741), (0.218906522651, 1.036100040616, -5.871702087648, 0.51691103693, 2.93099965992), (0.597715616797, 1.098569735529, -5.492892993503, 0.548077211535, 8.002978843865), (-4.061076782959, 0.330284748783, -10.151685393258, 0.164779292813, -54.374874378416), (-0.061634159174, 0.989835864082, -6.152242769474, 0.49382980681, -0.825236714702), (-5.178731710099, 0.145971427389, -11.269340320398, 0.072825247501, -69.339463700301), (1.857462542883, 1.306315556197, -4.233146067416, 0.651721747169, 24.870077033685), (-1.183196576925, 0.804878155449, -7.273805187224, 0.401554276253, -15.842144503458), (0.048473778839, 1.007993847619, -6.042134831461, 0.502888837532, 0.649028761547), (-6.015411992885, 0.007993847619, -12.106020603184, 0.003988136184, -80.542006203878), (0.458586138389, 1.075625787763, -5.63202247191, 0.536630459903, 6.140135978523), (0.936114228277, 1.154375307108, -5.154494382022, 0.575918650335, 12.533890957192), (-0.0, 1.0, -6.090608610299, 0.498900701348, -0.0), (0.005617977528, 1.000926464933, -6.084990632771, 0.499362915353, 0.075220646808), (0.478011526451, 1.078829243235, -5.612597083848, 0.538228666085, 6.400227843829), (-0.552504742093, 0.908886024095, -6.643113352392, 0.453443874867, -7.397638003508), (0.209358937095, 1.034525541044, -5.881249673204, 0.516125517989, 2.803164410067), (-0.200160245632, 0.96699142214, -6.290768855931, 0.482432698703, -2.68000059922), (0.185427390534, 1.030578971556, -5.905181219765, 0.514156571704, 2.48273834883), (0.105689165948, 1.017429280486, -5.984919444351, 0.507596181606, 1.415101321329), (0.0, 1.0, -6.090608610299, 0.498900701348, 0.0), (0.132422115864, 1.021837831524, -5.958186494435, 0.509795610811, 1.773036142836), (-0.386176480156, 0.936315343875, -6.476785090455, 0.467128381742, -5.170623142241), (0.323094682086, 1.05328178898, -5.767513928213, 0.525483023239, 4.326003592074), (-0.179917979484, 0.970329589597, -6.270526589783, 0.484098112789, -2.408971328464), (0.068375938267, 1.011275927819, -6.022232672033, 0.504526269646, 0.915504249847), (-0.03606102124, 0.994053149647, -6.126669631539, 0.495933813536, -0.482830934911), (-0.165055669796, 0.972780544356, -6.255664280095, 0.485320895837, -2.209975774957), (0.194371837518, 1.03205400709, -5.896236772781, 0.514892467966, 2.602498010404), (0.20059945091, 1.033081007536, -5.890009159389, 0.515404839209, 2.685881239524), (0.182542676731, 1.030103251216, -5.908065933569, 0.513919234493, 2.444114122042), (0.286619376895, 1.047266618747, -5.803989233404, 0.522482050591, 3.837625695358), (0.23295597089, 1.038416945777, -5.857652639409, 0.51806694254, 3.119111587846), (0.300947414782, 1.049629466338, -5.789661195517, 0.523660876911, 4.029467736727), (-5.989199129604, 0.012316630776, -12.079807739904, 0.006144775732, -80.191034965426), (0.283846761709, 1.046809384674, -5.80676184859, 0.522253936192, 3.80050238779), (-6.032763373653, 0.005132418261, -12.123371983953, 0.00256056707, -80.774328614906), (-4.652313128904, 0.232783514723, -10.742921739203, 0.116135858757, -62.291100482196), (-0.529216437397, 0.912726516079, -6.619825047696, 0.455359899011, -7.085824484574), (-5.970677946048, 0.015370973198, -12.061286556347, 0.007668589309, -79.94304974302)], [(55.363120125424, 1.827578215845, -4436.716024647631, 0.026817611144), (53.768917226873, 1.803747774434, -4438.310227546181, 0.026467926789), (64.253372458864, 1.960471361098, -4427.825772314191, 0.028767665409), (114.682513718101, 2.71429554325, -4377.396631054953, 0.039829169432), (80.511444023072, 2.203500038451, -4411.567700749983, 0.032333832104), (54.102250560206, 1.808730503093, -4437.976894212848, 0.026541042608), (54.102250560206, 1.808730503093, -4437.976894212848, 0.026541042608), (65.012362919757, 1.971816891662, -4427.066781853297, 0.028934148038), (74.026225872756, 2.106557791445, -4418.052918900298, 0.030911315978), (48.870747454563, 1.730529021736, -4443.208397318491, 0.025393525692), (42.978793770083, 1.642455002298, -4449.100351002971, 0.02410114062), (-50.046486925309, 0.251895805996, -4542.125631698363, 0.003696281623), (-61.597760039762, 0.079225227222, -4553.676904812815, 0.001162539211), (-66.616850563389, 0.004198928645, -4558.695995336443, 6.1614455e-05)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.123516720604, 0.123516720604, 7.15625, 253.15625, 7.15625), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.156058971593, 0.279575692197, 6.289855072464, 151.95652173913, 6.289855072464), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.130348795397, 0.409924487594, 5.753968253968, 152.785714285714, 5.753968253968), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.120909744696, 0.530834232291, 5.604166666667, 188.5, 5.604166666667), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.097087378641, 0.627921610931, 5.142857142857, 91.285714285714, 5.142857142857), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.011596548004, 0.639518158936, 3.583333333333, 7.0, 3.583333333333), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.036138079827, 0.675656238763, 4.785714285714, 129.5, 4.785714285714), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.040453074434, 0.716109313197, 4.6875, 72.0, 4.6875), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.0428802589, 0.758989572096, 4.416666666667, 145.5, 4.416666666667), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.758989572096, 0.0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.241010427904, 1.0, 4.176012461059, 16.857142857143, 4.176012461059)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (5, 2, 24.5, 0.005662121562), 0.059908607, 0.014253212128, 12.216901408451, 0.062407026428, 1.00513448149, 6.063201619417, -0.000684152306, 0.062407026428, 12.242165242165, 0.087670860143, 1.007213040492, 6.042198655586, -0.021687116137, 0.087670860143), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (4, 0, 20, 0.004622140051), 0.050434116514, 0.011999079885, 12.216901408451, 0.062407026428, 1.00513448149, 6.062174780046, -0.001710991677, 0.062407026428, 12.147727272727, -0.006767109295, 0.999443242221, 6.042903872357, -0.020981899366, -0.006767109295), ('Path', 8, 0.022471910112, 5.475733430966, (8, 3, 39.0, 0.009013173099), 0.085291891892, 0.020292300035, 12.219718309859, 0.065223927837, 1.005366239498, 6.065282957646, 0.001397185922, 0.065223927837, 12.224137931034, 0.069643549012, 1.005729859822, 6.044616580071, -0.019269191652, 0.069643549012), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (11, 4, 45.0, 0.010399815114), 0.107436488872, 0.025560852487, 12.222535211268, 0.068040829245, 1.005597997507, 6.066651834577, 0.002766062854, 0.068040829245, 12.394202898551, 0.239708516528, 1.019721800759, 6.052006120113, -0.01187965161, 0.239708516528), ('_', 3, 0.008426966292, 6.890770930245, (3, 2, 15.0, 0.003466605038), 0.040249874513, 0.009576086447, 12.191549295775, 0.037054913752, 1.003048659417, 6.060793864566, -0.003091907158, 0.037054913752, 12.161473087819, 0.006978705796, 1.000574166689, 6.044649361406, -0.019236410317, 0.006978705796), ('append', 16, 0.044943820225, 4.475733430966, (15, 12, 66.666666666667, 0.015407133503), 0.139431101511, 0.033172880603, 12.138028169014, -0.016466213008, 0.998645257261, 6.0682354239, 0.004349652177, -0.016466213008, 12.432352941176, 0.277858559154, 1.02286056091, 6.072279857636, 0.008394085913, 0.277858559154), ('args', 4, 0.011235955056, 6.475733430966, (4, 1, 23.0, 0.005315461058), 0.050434116514, 0.011999079885, 12.166197183099, 0.011702801076, 1.000962837343, 6.062174780046, -0.001710991677, 0.011702801076, 12.167613636364, 0.013119254341, 1.001079374751, 6.042903872357, -0.020981899366, 0.013119254341), ('artifacts', 4, 0.011235955056, 6.475733430966, (4, 1, 21.0, 0.004853247053), 0.050434116514, 0.011999079885, 12.169014084507, 0.014519702485, 1.001194595351, 6.062174780046, -0.001710991677, 0.014519702485, 12.227272727273, 0.07277834525, 1.005987772339, 6.042903872357, -0.020981899366, 0.07277834525), ('base', 5, 0.01404494382, 6.153805336079, (5, 1, 27.333333333333, 0.006316924736), 0.059908607, 0.014253212128, 12.171830985915, 0.017336603893, 1.001426353359, 6.063201619417, -0.000684152306, 0.017336603893, 12.205128205128, 0.050633823106, 1.004165851866, 6.042198655586, -0.021687116137, 0.050633823106), ('bool', 3, 0.008426966292, 6.890770930245, (3, 1, 16.0, 0.003697712041), 0.040249874513, 0.009576086447, 12.169014084507, 0.014519702485, 1.001194595351, 6.060793864566, -0.003091907158, 0.014519702485, 12.192634560907, 0.038140178884, 1.003137948621, 6.044649361406, -0.019236410317, 0.038140178884), ('check', 5, 0.01404494382, 6.153805336079, (5, 2, 23.0, 0.005315461058), 0.059908607, 0.014253212128, 12.219718309859, 0.065223927837, 1.005366239498, 6.063201619417, -0.000684152306, 0.065223927837, 12.145299145299, -0.009195236723, 0.99924347024, 6.042198655586, -0.021687116137, -0.009195236723), ('documented', 3, 0.008426966292, 6.890770930245, (3, 0, 19, 0.004391033048), 0.040249874513, 0.009576086447, 12.177464788732, 0.02297040671, 1.001889869376, 6.060793864566, -0.003091907158, 0.02297040671, 12.14447592068, -0.010018461343, 0.999175740181, 6.044649361406, -0.019236410317, -0.010018461343), ('dst', 3, 0.008426966292, 6.890770930245, (3, 0, 19, 0.004391033048), 0.040249874513, 0.009576086447, 12.166197183099, 0.011702801076, 1.000962837343, 6.060793864566, -0.003091907158, 0.011702801076, 12.14447592068, -0.010018461343, 0.999175740181, 6.044649361406, -0.019236410317, -0.010018461343), ('errors', 23, 0.064606741573, 3.952171474909, (23, 10, 90.333333333333, 0.020876665896), 0.176986066975, 0.04210780525, 12.228169014085, 0.073674632062, 1.006061513523, 6.069750320557, 0.005864548834, 0.073674632062, 12.645645645646, 0.491151263623, 1.040409024694, 6.113384848449, 0.049499076726, 0.491151263623), ('failures', 5, 0.01404494382, 6.153805336079, (5, 2, 28.0, 0.006470996071), 0.059908607, 0.014253212128, 12.16338028169, 0.008885899668, 1.000731079335, 6.063201619417, -0.000684152306, 0.008885899668, 12.188034188034, 0.033539806012, 1.002759457116, 6.042198655586, -0.021687116137, 0.033539806012), ('findall', 3, 0.008426966292, 6.890770930245, (3, 2, 13.666666666667, 0.003158462368), 0.040249874513, 0.009576086447, 12.219718309859, 0.065223927837, 1.005366239498, 6.060793864566, -0.003091907158, 0.065223927837, 12.090651558074, -0.063842823949, 0.994747389571, 6.044649361406, -0.019236410317, -0.063842823949), ('list', 7, 0.019662921348, 5.668378508909, (7, 5, 33.0, 0.007626531084), 0.077256022676, 0.018380438714, 12.242253521127, 0.087759139104, 1.007220303564, 6.064700405264, 0.000814633541, 0.087759139104, 12.25787965616, 0.103385274138, 1.008505929649, 6.043168377395, -0.020717394328, 0.103385274138), ('main', 5, 0.01404494382, 6.153805336079, (5, 0, 26, 0.006008782066), 0.059908607, 0.014253212128, 12.143661971831, -0.010832410191, 0.999108773278, 6.063201619417, -0.000684152306, -0.010832410191, 12.153846153846, -0.000648228176, 0.999946667615, 6.042198655586, -0.021687116137, -0.000648228176), ('missing', 4, 0.011235955056, 6.475733430966, (4, 0, 24, 0.005546568061), 0.050434116514, 0.011999079885, 12.185915492958, 0.031421110935, 1.0025851434, 6.062174780046, -0.001710991677, 0.031421110935, 12.136363636364, -0.018130745659, 0.998508309347, 6.042903872357, -0.020981899366, -0.018130745659), ('name', 4, 0.011235955056, 6.475733430966, (4, 0, 24, 0.005546568061), 0.050434116514, 0.011999079885, 12.169014084507, 0.014519702485, 1.001194595351, 6.062174780046, -0.001710991677, 0.014519702485, 12.204545454545, 0.050051072523, 1.004117906591, 6.042903872357, -0.020981899366, 0.050051072523), ('needle', 3, 0.008426966292, 6.890770930245, (3, 0, 18, 0.004159926046), 0.040249874513, 0.009576086447, 12.166197183099, 0.011702801076, 1.000962837343, 6.060793864566, -0.003091907158, 0.011702801076, 12.093484419263, -0.061009962759, 0.994980460656, 6.044649361406, -0.019236410317, -0.061009962759), ('ok', 9, 0.025280898876, 5.305808429524, (9, 5, 44.0, 0.010168708112), 0.092975717364, 0.022120404542, 12.211267605634, 0.056773223611, 1.004670965474, 6.065792280089, 0.001906508366, 0.056773223611, 12.28818443804, 0.133690056018, 1.010999228089, 6.046606141692, -0.017279630031, 0.133690056018), ('parser', 4, 0.011235955056, 6.475733430966, (4, 1, 23.0, 0.005315461058), 0.050434116514, 0.011999079885, 12.211267605634, 0.056773223611, 1.004670965474, 6.062174780046, -0.001710991677, 0.056773223611, 12.176136363636, 0.021641981614, 1.001780574406, 6.042903872357, -0.020981899366, 0.021641981614), ('path', 8, 0.022471910112, 5.475733430966, (7, 2, 36.0, 0.008319852092), 0.085291891892, 0.020292300035, 12.123943661972, -0.030550720051, 0.99748646722, 6.065282957646, 0.001397185922, -0.030550720051, 12.313218390805, 0.158724008782, 1.013058873845, 6.044616580071, -0.019269191652, 0.158724008782), ('print', 7, 0.019662921348, 5.668378508909, (7, 2, 34.0, 0.007857638086), 0.077256022676, 0.018380438714, 12.16338028169, 0.008885899668, 1.000731079335, 6.064700405264, 0.000814633541, 0.008885899668, 12.318051575931, 0.163557193909, 1.013456519767, 6.043168377395, -0.020717394328, 0.163557193909), ('published', 3, 0.008426966292, 6.890770930245, (3, 0, 19, 0.004391033048), 0.040249874513, 0.009576086447, 12.177464788732, 0.02297040671, 1.001889869376, 6.060793864566, -0.003091907158, 0.02297040671, 12.14447592068, -0.010018461343, 0.999175740181, 6.044649361406, -0.019236410317, -0.010018461343), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (4, 1, 21.666666666667, 0.005007318388), 0.050434116514, 0.011999079885, 12.197183098592, 0.042688716569, 1.003512175433, 6.062174780046, -0.001710991677, 0.042688716569, 12.261363636364, 0.106869254341, 1.00879257096, 6.042903872357, -0.020981899366, 0.106869254341), ('re', 5, 0.01404494382, 6.153805336079, (5, 3, 24.166666666667, 0.005585085895), 0.059908607, 0.014253212128, 12.154929577465, 0.000435195442, 1.00003580531, 6.063201619417, -0.000684152306, 0.000435195442, 12.182336182336, 0.027841800314, 1.002290658866, 6.042198655586, -0.021687116137, 0.027841800314), ('read', 6, 0.016853932584, 5.890770930245, (6, 5, 21.5, 0.004968800555), 0.068817493173, 0.016372778094, 12.188732394366, 0.034238012344, 1.002816901408, 6.064019912531, 0.000134140808, 0.034238012344, 12.337142857143, 0.18264847512, 1.015027237611, 6.042331135586, -0.021554636137, 0.18264847512), ('read_text', 3, 0.008426966292, 6.890770930245, (3, 0, 18, 0.004159926046), 0.040249874513, 0.009576086447, 12.216901408451, 0.062407026428, 1.00513448149, 6.060793864566, -0.003091907158, 0.062407026428, 12.186968838527, 0.032474456504, 1.002671806451, 6.044649361406, -0.019236410317, 0.032474456504), ('rel', 16, 0.044943820225, 4.475733430966, (16, 1, 65.5, 0.015137508667), 0.139431101511, 0.033172880603, 12.219718309859, 0.065223927837, 1.005366239498, 6.0682354239, 0.004349652177, 0.065223927837, 12.591176470588, 0.436682088566, 1.035927622725, 6.072279857636, 0.008394085913, 0.436682088566), ('replace', 3, 0.008426966292, 6.890770930245, (3, 0, 18, 0.004159926046), 0.040249874513, 0.009576086447, 12.171830985915, 0.017336603893, 1.001426353359, 6.060793864566, -0.003091907158, 0.017336603893, 12.155807365439, 0.001312983417, 1.00010802452, 6.044649361406, -0.019236410317, 0.001312983417), ('root', 15, 0.042134831461, 4.568842835358, (15, 8, 66.0, 0.015253062168), 0.133435977377, 0.031746545051, 12.230985915493, 0.07649153347, 1.006293271531, 6.067964294208, 0.004078522485, 0.07649153347, 12.49853372434, 0.344039342318, 1.028305524813, 6.067544621821, 0.003658850097, 0.344039342318), ('s', 5, 0.01404494382, 6.153805336079, (4, 2, 27.0, 0.006239889069), 0.059908607, 0.014253212128, 12.225352112676, 0.070857730654, 1.005829755515, 6.063201619417, -0.000684152306, 0.070857730654, 12.225071225071, 0.070576843049, 1.005806645742, 6.042198655586, -0.021687116137, 0.070576843049), ('sdf', 4, 0.011235955056, 6.475733430966, (4, 1, 23.5, 0.00543101456), 0.050434116514, 0.011999079885, 12.180281690141, 0.025787308118, 1.002121627384, 6.062174780046, -0.001710991677, 0.025787308118, 12.139204545455, -0.015289836568, 0.998742042566, 6.042903872357, -0.020981899366, -0.015289836568), ('self_test', 3, 0.008426966292, 6.890770930245, (3, 0, 18, 0.004159926046), 0.040249874513, 0.009576086447, 12.171830985915, 0.017336603893, 1.001426353359, 6.060793864566, -0.003091907158, 0.017336603893, 12.101983002833, -0.05251137919, 0.99567967391, 6.044649361406, -0.019236410317, -0.05251137919), ('set', 3, 0.008426966292, 6.890770930245, (3, 2, 13.666666666667, 0.003158462368), 0.040249874513, 0.009576086447, 12.154929577465, 0.000435195442, 1.00003580531, 6.060793864566, -0.003091907158, 0.000435195442, 12.090651558074, -0.063842823949, 0.994747389571, 6.044649361406, -0.019236410317, -0.063842823949), ('shutil', 3, 0.008426966292, 6.890770930245, (3, 1, 17.333333333333, 0.004005854711), 0.040249874513, 0.009576086447, 12.16338028169, 0.008885899668, 1.000731079335, 6.060793864566, -0.003091907158, 0.008885899668, 12.175637393768, 0.021143011745, 1.001739522113, 6.044649361406, -0.019236410317, 0.021143011745), ('sorted', 9, 0.025280898876, 5.305808429524, (9, 4, 35.5, 0.00820429859), 0.092975717364, 0.022120404542, 12.154929577465, 0.000435195442, 1.00003580531, 6.065792280089, 0.001906508366, 0.000435195442, 12.250720461095, 0.096226079073, 1.00791691337, 6.046606141692, -0.017279630031, 0.096226079073), ('str', 13, 0.036516853933, 4.775293712825, (12, 7, 60.0, 0.013866420153), 0.120870106332, 0.028756924118, 12.219718309859, 0.065223927837, 1.005366239498, 6.067360847171, 0.003475075448, 0.065223927837, 12.448979591837, 0.294485209814, 1.024228503511, 6.05905587301, -0.004829898713, 0.294485209814), ('subscribed', 3, 0.008426966292, 6.890770930245, (3, 0, 19, 0.004391033048), 0.040249874513, 0.009576086447, 12.12676056338, -0.027733818642, 0.997718225228, 6.060793864566, -0.003091907158, -0.027733818642, 12.127478753541, -0.027015628481, 0.997777313672, 6.044649361406, -0.019236410317, -0.027015628481), ('target', 3, 0.008426966292, 6.890770930245, (3, 0, 18, 0.004159926046), 0.040249874513, 0.009576086447, 12.171830985915, 0.017336603893, 1.001426353359, 6.060793864566, -0.003091907158, 0.017336603893, 12.155807365439, 0.001312983417, 1.00010802452, 6.044649361406, -0.019236410317, 0.001312983417), ('tmp', 4, 0.011235955056, 6.475733430966, (4, 2, 20.0, 0.004622140051), 0.050434116514, 0.011999079885, 12.16338028169, 0.008885899668, 1.000731079335, 6.062174780046, -0.001710991677, 0.008885899668, 12.136363636364, -0.018130745659, 0.998508309347, 6.042903872357, -0.020981899366, -0.018130745659), ('warnings', 13, 0.036516853933, 4.775293712825, (12, 7, 53.333333333333, 0.012325706802), 0.120870106332, 0.028756924118, 12.219718309859, 0.065223927837, 1.005366239498, 6.067360847171, 0.003475075448, 0.065223927837, 12.571428571429, 0.416934189406, 1.034302882234, 6.05905587301, -0.004829898713, 0.416934189406), ('work', 4, 0.011235955056, 6.475733430966, (4, 0, 24, 0.005546568061), 0.050434116514, 0.011999079885, 12.166197183099, 0.011702801076, 1.000962837343, 6.062174780046, -0.001710991677, 0.011702801076, 12.221590909091, 0.067096527068, 1.005520305902, 6.042903872357, -0.020981899366, 0.067096527068)], (45, (0.083232795301, 0.033539806012, -0.063842823949, 0.491151263623), (0.031045524081, 0.02297040671, -0.030550720051, 0.087759139104)), ((0, 11, 3, 3, 15, 13), ([], ['documented', 'dst', 'findall', 'missing', 'needle', 'published', 'sdf', 'self_test', 'set', 'subscribed', 'tmp'], ['EXPECTED_SUBSCRIBE', 'check', 'main'], ['_', 'replace', 'target'], ['EXPECTED_PUBLISH', 'Path', 'args', 'artifacts', 'base', 'bool', 'failures', 'name', 'parser', 're', 'read_text', 's', 'shutil', 'sorted', 'work'], ['REQUIRED', 'append', 'errors', 'list', 'ok', 'path', 'print', 'rcl_hits', 'read', 'rel', 'root', 'str', 'warnings']), [('errors', 23, 3.952171474909, 90.333333333333, 0.491151263623, 0.073674632062), ('append', 16, 4.475733430966, 66.666666666667, 0.277858559154, -0.016466213008), ('rel', 16, 4.475733430966, 65.5, 0.436682088566, 0.065223927837), ('root', 15, 4.568842835358, 66.0, 0.344039342318, 0.07649153347), ('str', 13, 4.775293712825, 60.0, 0.294485209814, 0.065223927837), ('warnings', 13, 4.775293712825, 53.333333333333, 0.416934189406, 0.065223927837), ('REQUIRED', 11, 5.016301812329, 45.0, 0.239708516528, 0.068040829245), ('ok', 9, 5.305808429524, 44.0, 0.133690056018, 0.056773223611), ('sorted', 9, 5.305808429524, 35.5, 0.096226079073, 0.000435195442), ('Path', 8, 5.475733430966, 39.0, 0.069643549012, 0.065223927837)], [('_', 3, 6.890770930245, 15.0, 0.006978705796, 0.037054913752), ('bool', 3, 6.890770930245, 16.0, 0.038140178884, 0.014519702485), ('documented', 3, 6.890770930245, 19, -0.010018461343, 0.02297040671), ('dst', 3, 6.890770930245, 19, -0.010018461343, 0.011702801076), ('findall', 3, 6.890770930245, 13.666666666667, -0.063842823949, 0.065223927837), ('needle', 3, 6.890770930245, 18, -0.061009962759, 0.011702801076), ('published', 3, 6.890770930245, 19, -0.010018461343, 0.02297040671), ('read_text', 3, 6.890770930245, 18, 0.032474456504, 0.062407026428), ('replace', 3, 6.890770930245, 18, 0.001312983417, 0.017336603893), ('self_test', 3, 6.890770930245, 18, -0.05251137919, 0.017336603893)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-brotli inventory")
 if any("identifier-brotli" in t for t in md_texts): p.append("md identifier-brotli anchor divergence")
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
  self.assertTrue(problems(src,["identifier-brotli"]))
if __name__=="__main__": unittest.main()
