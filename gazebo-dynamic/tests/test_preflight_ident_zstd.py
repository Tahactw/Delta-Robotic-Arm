import ast,collections,math,os,unittest
# Distinct case-sensitively; ZSTD-model FSE-literal sequence profile.
# Prefix rule: sequence crossing k counted in first prefix >= its end position; header labelled separately.
# Header symbol definitions: 6 bits per LL/ML symbol excluding EOB, 8 per explicit OF symbol.
# Dis-merged variant pinned literally as f_i<2 merged, as stated.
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
 Bbrot0,br_header0,br_payload0,br_cmd0,br_ch0,br_lf0,br_ll0,br_cp0,br_cf0,br_cl0,br_df0,br_dl0,br_ds0,br_ok0,br_syms0,br_tok0,br_ring0=brotli(x)
 def zstd(seq,W=128,Lmax=24,min_match=3,no_overlap=False,lazy=False,tie_largest=False,ring_size=3,fse_L=4096,lit_huffman=False,entry_width=4,header_excluded=False,max_len=15):
  seq=list(seq); n=len(seq)
  _,tokens,_ok=lz77(seq,W=W,Lmax=Lmax,min_match=min_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest)
  syms=sorted(set(seq)); Vseq=len(syms)
  sequences=[]; pending=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": pending.append((start,val))
   else:
    sequences.append((pending[0][0] if pending else start,pending,ell,val))
    pending=[]
  if pending:
   sequences.append((pending[0][0],pending,0,0))
  literals=[sym for sstart,lits,ML,OF in sequences for pos,sym in lits]
  if lit_huffman:
   lf=[collections.Counter(literals).get(s,0) for s in syms]
   llens=pm_lengths(lf,max_len)
   lit_bits=sum(lf[i]*llens[i] for i in range(Vseq))
   lit_q=None; lit_emit=[llens[syms.index(sym)] for sym in literals]
  elif literals:
   _cross,lit_bits,_E,_cur,lit_q,_C,_alpha,_recs,_ok2,_st,_cons,_L,_slots,_nb,_vis,lit_emit=tans(literals,L=fse_L)
  else:
   lit_bits=0; lit_q={}; lit_emit=[]
  # repeat offsets
  ring=[]; of_codes=[]
  for sstart,lits,ML,OF in sequences:
   if ML==0: of_codes.append(None); continue
   if ring_size and OF in ring:
    of_codes.append(("R",ring.index(OF)+1))
   else:
    of_codes.append(("OF",OF))
   if ring_size:
    ring=[OF]+[r for r in ring if r!=OF]
    ring=ring[:ring_size]
  ll_vals=sorted(set(len(lits) for sstart,lits,ML,OF in sequences))
  ml_vals=sorted(set(ML for sstart,lits,ML,OF in sequences if ML>0))
  of_vals=sorted(set(of_codes)-{None},key=lambda t:(0,t[1]) if t[0]=="R" else (1,t[1]))
  def alpha_lengths(vals,counts):
   freqs=[counts.get(v,0) for v in vals]
   return freqs,pm_lengths(freqs,max_len)
  ll_counts=collections.Counter(len(lits) for sstart,lits,ML,OF in sequences)
  ll_alpha=ll_vals+[("EOB",)]
  ll_freq=[ll_counts.get(v,0) for v in ll_vals]+[1]
  ll_len=pm_lengths(ll_freq,max_len)
  ml_counts=collections.Counter(ML for sstart,lits,ML,OF in sequences if ML>0)
  ml_freq,ml_len=alpha_lengths(ml_vals,ml_counts)
  of_counts=collections.Counter(c for c in of_codes if c is not None)
  of_freq,of_len=alpha_lengths(of_vals,of_counts)
  explicit_of=sum(1 for v in of_vals if v[0]=="OF")
  header=0 if header_excluded else 8+entry_width*Vseq+entry_width*(len(ll_alpha)+len(ml_vals)+len(of_vals))+6*(len(ll_vals)+len(ml_vals))+8*explicit_of
  payload=lit_bits+ll_len[-1]
  seq_charges=[]
  lit_pos=0
  for (sstart,lits,ML,OF),code in zip(sequences,of_codes):
   lit_charge=sum(lit_emit[lit_pos:lit_pos+len(lits)]); lit_pos+=len(lits)
   ll_charge=ll_len[ll_vals.index(len(lits))]
   ml_charge=ml_len[ml_vals.index(ML)] if ML>0 else 0
   of_charge=of_len[of_vals.index(code)] if code is not None else 0
   seq_charges.append((lit_charge,ll_charge,ml_charge,of_charge))
   payload+=ll_charge+ml_charge+of_charge
  out=[]
  for sstart,lits,ML,OF in sequences:
   for pos,sym in lits: out.append(sym)
   for _ in range(ML): out.append(out[-OF])
  ok=(out==seq)
  return (header+payload,header,payload,sequences,seq_charges,lit_bits,lit_q,ll_vals,ll_freq,ll_len,ml_vals,ml_freq,ml_len,of_vals,of_freq,of_len,of_codes,ok,syms,tokens,ring,literals)
 Blz0,def_header,def_payload,zs_seqs,zs_charges,zs_lit_bits,zs_lit_q,zs_ll_vals,zs_ll_freq,zs_ll_len,zs_ml_vals,zs_ml_freq,zs_ml_len,zs_of_vals,zs_of_freq,zs_of_len,zs_of_codes,lzdec_ok,def_syms,lz_tokens,zs_ring,zs_literals=zstd(x)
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
 lit_share=zs_lit_bits/len(zs_literals) if zs_literals else 0.0
 for (sstart,slits,ML,OF),(lc,llc,mlc,ofc) in zip(zs_seqs,zs_charges):
  for pos,sym in slits: alloc[pos]=lit_share
  if ML:
   cstart=sstart+len(slits)
   for j in range(cstart,cstart+ML): alloc[j]=(llc+mlc+ofc)/ML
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
 _lo=zstd(x,min_match=N+1) if N else zstd(x)
 lit_only=_lo[0]
 stored=8+32+8*N
 def kraft(lengths): return sum(2.0**-l for l in lengths if l>0)
 def wmean(freqs,lengths):
  tot=sum(freqs)
  return sum(f*l for f,l in zip(freqs,lengths))/tot if tot else 0.0
 rep_count=sum(1 for c in zs_of_codes if c and c[0]=="R")
 exp_count=sum(1 for c in zs_of_codes if c and c[0]=="OF")
 lit_freq_all=collections.Counter(zs_literals)
 quant_dist=[(s,lit_freq_all.get(s,0),zs_lit_q.get(s,0) if zs_lit_q else 0,
  r12(abs((zs_lit_q.get(s,0)/4096)-(lit_freq_all.get(s,0)/len(zs_literals)))) if zs_literals and zs_lit_q else 0.0) for s in def_syms]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  def_header,def_payload,def_header/Blz0 if Blz0 else 0.0,
  def_payload/Blz0 if Blz0 else 0.0,def_payload/N if N else 0.0,
  zs_lit_bits,len(zs_seqs),len(zs_literals),len(matches),
  len(zs_literals),covered_match,
  rep_count,rep_count/(rep_count+exp_count) if rep_count+exp_count else 0.0,
  exp_count,exp_count/(rep_count+exp_count) if rep_count+exp_count else 0.0,
  kraft(zs_ll_len),kraft(zs_ml_len),kraft(zs_of_len),
  wmean(zs_ll_freq,zs_ll_len),wmean(zs_ml_freq,zs_ml_len),wmean(zs_of_freq,zs_of_len),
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
  Blzss0/N if N else 0.0,Bdef0/N if N else 0.0,Bbrot0/N if N else 0.0))
 totals=(Bbrot0,Bdef0,Blzss0,Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
 comp_rows=[tuple(r12(v) for v in (Blz0-Tx,Blz0/Tx if Tx else 0.0,Tx-Blz0)) for Tx in totals]
 def dist_counts(vals):
  out=[]
  for l in sorted(set(vals)):
   c=sum(1 for v in vals if v==l)
   out.append((l,c,r12(c/len(vals)) if vals else 0.0))
  return out
 def top_lit(reverse=True):
  items=sorted(lit_counts.items(),key=lambda kv:(-kv[1],kv[0])) if reverse else sorted(lit_counts.items(),key=lambda kv:(kv[1],kv[0]))
  return items[:10]
 dist=(dist_counts([len(s[1]) for s in zs_seqs]),
  dist_counts([s[2] for s in zs_seqs if s[2]>0]),
  dist_counts([s[3] for s in zs_seqs if s[2]>0]),
  stats([len(s[1]) for s in zs_seqs]),
  stats([s[2] for s in zs_seqs if s[2]>0]),
  stats([s[3] for s in zs_seqs if s[2]>0]),
  dist_counts(zs_ll_len),dist_counts(zs_ml_len),dist_counts(zs_of_len),
  [(v,zs_ll_freq[i],zs_ll_len[i]) for i,v in enumerate(zs_ll_vals)],
  [(v,zs_ml_freq[i],zs_ml_len[i]) for i,v in enumerate(zs_ml_vals)],
  [(v,zs_of_freq[i],zs_of_len[i]) for i,v in enumerate(zs_of_vals)],
  quant_dist,top_lit(),top_lit(False),tuple(zs_ring),lzdec_ok)
 cum=0; tok_rows=[]
 for idx,((sstart,slits,ML,OF),(lc,llc,mlc,ofc)) in enumerate(zip(zs_seqs,zs_charges)):
  cum+=lc+llc+mlc+ofc
  tok_rows.append((idx+1,sstart+1,len(slits),ML,OF,lc,llc,mlc,ofc,cum))
 cw_top=tok_rows[:10]; cw_bot=tok_rows[-10:]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  inside=[(s,ch) for s,ch in zip(zs_seqs,zs_charges) if s[0]+len(s[1])+s[2]<=k]
  payk=sum(sum(ch) for s,ch in inside)
  row=[k,len(inside),payk,payk/k if k else 0.0,(def_header+payk)/k if k else 0.0]
  row+=[payk/k-prev,(payk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=payk/k
 merges=pref
 def var_row(seq,**kw):
  out=zstd(seq,**kw)
  B2,header,payload,seqs=out[0],out[1],out[2],out[3]
  ok2=out[17]
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,header,payload,len(seqs),
   sum(len(s[1]) for s in seqs),sum(1 for s in seqs if s[2]>0),
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,W=32),var_row(x,W=64),var_row(x,W=256),
  var_row(x,Lmax=8),var_row(x,Lmax=16),var_row(x,Lmax=32),
  var_row(x,min_match=2),var_row(x,min_match=4),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),
  var_row(x,ring_size=0),var_row(x,ring_size=2),var_row(x,ring_size=4),
  var_row(x,fse_L=1024),var_row(x,fse_L=8192),
  var_row(x,lit_huffman=True),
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
  out=zstd(seq2); B2=out[0]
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
 ent_comps=[(Bbrot0/N)*math.log(2),(Bdef0/N)*math.log(2),(Blzss0/N)*math.log(2),(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=zstd(seq2); B2=out[0]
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 5582, 7.774373259053, 1.029289456547, 1.15259846826, 0.867604831637, 739.029829800603, 1320, 4262, 0.236474381942, 0.763525618058, 5.935933147632, 3851, 37, 554, 36, 554, 164, 3, 0.083333333333, 33, 0.916666666667, 1.0, 1.0, 1.0, 4.342105263158, 2.166666666667, 4.666666666667, 5744, 162, 5577, -5, 5784, 202, 5744, 162, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605, 6.770194986072, 4849, 6.898328690808, 28, 6.782729805014, 8.532033426184, 8.994428969359, 9.545961002786, 8.392757660167, 7.505571030641, 7.25069637883, 7.505571030641, 7.465181058496, 10.99721448468), [(-2314, 0.706940222898, 2314), (222, 1.041417910448, -222), (193, 1.035813694563, -193), (376, 1.072224356512, -376), (193, 1.035813694563, -193), (-444, 0.926319283107, 444), (-544, 0.911198171727, 544), (-876, 0.864354289254, 876), (-1272, 0.814414940181, 1272), (712, 1.146201232033, -712), (629, 1.126993741167, -629), (712.0, 1.146201232033, -712.0), (386, 1.07428791378, -386), (-162, 0.971796657382, 162), (-162, 0.971796657382, 162), (739.029829800603, 1.15259846826, -739.029829800603), (737.029829800603, 1.152122676489, -737.029829800603), (721, 1.148323390249, -721), (710, 1.145730706076, -710), (-1019.417244099215, 0.845576001879, 1019.417244099215), (-70, 0.987615003539, 70), (663.755493535626, 1.134957807133, -663.755493535626), (725.230876850457, 1.149323729101, -725.230876850457), (1105.442640524726, 1.246940349862, -1105.442640524726), (-682, 0.891123882503, 682)], ([(0, 1, 0.027027027027), (1, 6, 0.162162162162), (2, 4, 0.108108108108), (3, 2, 0.054054054054), (4, 1, 0.027027027027), (5, 1, 0.027027027027), (6, 1, 0.027027027027), (7, 1, 0.027027027027), (8, 2, 0.054054054054), (9, 3, 0.081081081081), (11, 2, 0.054054054054), (15, 1, 0.027027027027), (18, 1, 0.027027027027), (19, 1, 0.027027027027), (27, 1, 0.027027027027), (29, 1, 0.027027027027), (32, 1, 0.027027027027), (36, 1, 0.027027027027), (37, 2, 0.054054054054), (38, 1, 0.027027027027), (45, 1, 0.027027027027), (52, 1, 0.027027027027), (62, 1, 0.027027027027)], [(3, 16, 0.444444444444), (4, 8, 0.222222222222), (5, 7, 0.194444444444), (6, 2, 0.055555555556), (8, 1, 0.027777777778), (13, 1, 0.027777777778), (16, 1, 0.027777777778)], [(3, 1, 0.027777777778), (4, 2, 0.055555555556), (5, 3, 0.083333333333), (6, 3, 0.083333333333), (7, 2, 0.055555555556), (8, 2, 0.055555555556), (9, 3, 0.083333333333), (10, 1, 0.027777777778), (11, 1, 0.027777777778), (13, 2, 0.055555555556), (16, 1, 0.027777777778), (22, 1, 0.027777777778), (26, 1, 0.027777777778), (28, 1, 0.027777777778), (33, 1, 0.027777777778), (35, 1, 0.027777777778), (45, 1, 0.027777777778), (49, 1, 0.027777777778), (77, 1, 0.027777777778), (83, 1, 0.027777777778), (84, 1, 0.027777777778), (94, 1, 0.027777777778), (98, 1, 0.027777777778), (104, 1, 0.027777777778), (105, 1, 0.027777777778), (117, 1, 0.027777777778)], (14.972972972973, 8.0, 16.471903164605, 0, 62), (4.555555555556, 4.0, 2.692009208797, 3, 16), (32.333333333333, 12.0, 35.90109871423, 3, 117), [(3, 1, 0.041666666667), (4, 5, 0.208333333333), (5, 18, 0.75)], [(1, 1, 0.142857142857), (2, 1, 0.142857142857), (3, 1, 0.142857142857), (5, 4, 0.571428571429)], [(4, 5, 0.185185185185), (5, 22, 0.814814814815)], [(0, 1, 5), (1, 6, 3), (2, 4, 4), (3, 2, 5), (4, 1, 5), (5, 1, 5), (6, 1, 5), (7, 1, 5), (8, 2, 4), (9, 3, 4), (11, 2, 4), (15, 1, 5), (18, 1, 5), (19, 1, 5), (27, 1, 5), (29, 1, 5), (32, 1, 5), (36, 1, 5), (37, 2, 4), (38, 1, 5), (45, 1, 5), (52, 1, 5), (62, 1, 5)], [(3, 16, 1), (4, 8, 2), (5, 7, 3), (6, 2, 5), (8, 1, 5), (13, 1, 5), (16, 1, 5)], [(('R', 1), 3, 4), (('OF', 3), 1, 5), (('OF', 4), 2, 5), (('OF', 5), 3, 4), (('OF', 6), 2, 5), (('OF', 7), 2, 4), (('OF', 8), 2, 4), (('OF', 9), 1, 5), (('OF', 10), 1, 5), (('OF', 11), 1, 5), (('OF', 13), 2, 4), (('OF', 16), 1, 5), (('OF', 22), 1, 5), (('OF', 26), 1, 5), (('OF', 28), 1, 5), (('OF', 33), 1, 5), (('OF', 35), 1, 5), (('OF', 45), 1, 5), (('OF', 49), 1, 5), (('OF', 77), 1, 5), (('OF', 83), 1, 5), (('OF', 84), 1, 5), (('OF', 94), 1, 5), (('OF', 98), 1, 5), (('OF', 104), 1, 5), (('OF', 105), 1, 5), (('OF', 117), 1, 5)], [('ArgumentParser', 2, 15, 5.2001072e-05), ('COLOUR_GROUPS', 2, 15, 5.2001072e-05), ('COLOUR_MIN_COUNT', 2, 15, 5.2001072e-05), ('Check', 11, 79, 0.000568486293), ('ET', 2, 15, 5.2001072e-05), ('EXPECTED_COLOUR', 2, 15, 5.2001072e-05), ('FAIL', 13, 93, 0.000760625846), ('ImportError', 1, 8, 0.000148070848), ('Iterable', 1, 8, 0.000148070848), ('ModuleNotFoundError', 1, 8, 0.000148070848), ('OSError', 1, 8, 0.000148070848), ('Optional', 3, 22, 4.4068705e-05), ('PASS', 11, 79, 0.000568486293), ('ParseError', 1, 8, 0.000148070848), ('Path', 11, 79, 0.000568486293), ('REQUIRED_FILES', 2, 15, 5.2001072e-05), ('REQUIRED_MODULES', 2, 15, 5.2001072e-05), ('Sequence', 2, 15, 5.2001072e-05), ('SystemExit', 1, 8, 0.000148070848), ('TOOLS', 2, 15, 5.2001072e-05), ('TimeoutExpired', 1, 8, 0.000148070848), ('ValueError', 2, 15, 5.2001072e-05), ('WARN', 11, 79, 0.000568486293), ('X_OK', 1, 8, 0.000148070848), ('__class__', 1, 8, 0.000148070848), ('__file__', 1, 8, 0.000148070848), ('__name__', 2, 15, 5.2001072e-05), ('access', 1, 8, 0.000148070848), ('action', 1, 8, 0.000148070848), ('add_argument', 2, 15, 5.2001072e-05), ('allow_unbuilt', 4, 30, 0.000104002144), ('allow_unbuilt_plugin', 1, 8, 0.000148070848), ('any', 1, 8, 0.000148070848), ('append', 5, 37, 7.932367e-06), ('arg', 3, 22, 4.4068705e-05), ('argparse', 2, 15, 5.2001072e-05), ('args', 7, 51, 0.000184207186), ('argv', 3, 22, 4.4068705e-05), ('asdict', 1, 8, 0.000148070848), ('attrib', 3, 22, 4.4068705e-05), ('b', 2, 15, 5.2001072e-05), ('base', 3, 22, 4.4068705e-05), ('bool', 4, 30, 0.000104002144), ('build_parser', 2, 15, 5.2001072e-05), ('c', 4, 30, 0.000104002144), ('cand', 4, 30, 0.000104002144), ('candidates', 4, 30, 0.000104002144), ('capture_output', 2, 15, 5.2001072e-05), ('check', 9, 65, 0.00037634674), ('check_colours', 2, 15, 5.2001072e-05), ('check_files', 2, 15, 5.2001072e-05), ('check_modules', 2, 15, 5.2001072e-05), ('check_tools', 2, 15, 5.2001072e-05), ('check_world_validation', 2, 15, 5.2001072e-05), ('checks', 20, 143, 0.001188973657), ('classify_colour', 2, 15, 5.2001072e-05), ('colour', 6, 44, 8.813741e-05), ('counts', 8, 58, 0.000280276963), ('cwd', 2, 15, 5.2001072e-05), ('dataclass', 1, 8, 0.000148070848), ('description', 1, 8, 0.000148070848), ('detail', 10, 72, 0.000472416516), ('dict', 1, 8, 0.000148070848), ('diffuse', 4, 30, 0.000104002144), ('dumps', 1, 8, 0.000148070848), ('endswith', 1, 8, 0.000148070848), ('entries', 2, 15, 5.2001072e-05), ('environ', 1, 8, 0.000148070848), ('errors', 1, 8, 0.000148070848), ('exc', 4, 30, 0.000104002144), ('executable', 1, 8, 0.000148070848), ('expanduser', 1, 8, 0.000148070848), ('expected', 4, 30, 0.000104002144), ('failed', 4, 30, 0.000104002144), ('file', 1, 8, 0.000148070848), ('find', 1, 8, 0.000148070848), ('find_root', 2, 15, 5.2001072e-05), ('find_spec', 1, 8, 0.000148070848), ('findall', 1, 8, 0.000148070848), ('float', 2, 15, 5.2001072e-05), ('found', 3, 22, 4.4068705e-05), ('g', 1, 8, 0.000148070848), ('get', 4, 30, 0.000104002144), ('getroot', 1, 8, 0.000148070848), ('group', 11, 79, 0.000568486293), ('help', 1, 8, 0.000148070848), ('here', 2, 15, 5.2001072e-05), ('hint', 5, 37, 7.932367e-06), ('importlib', 1, 8, 0.000148070848), ('indent', 1, 8, 0.000148070848), ('int', 1, 8, 0.000148070848), ('is_dir', 1, 8, 0.000148070848), ('is_file', 9, 65, 0.00037634674), ('items', 2, 15, 5.2001072e-05), ('iter', 2, 15, 5.2001072e-05), ('join', 3, 22, 4.4068705e-05), ('json', 2, 15, 5.2001072e-05), ('len', 3, 22, 4.4068705e-05), ('line', 3, 22, 4.4068705e-05), ('lines', 5, 37, 7.932367e-06), ('link', 6, 44, 8.813741e-05), ('list', 6, 44, 8.813741e-05), ('lower', 1, 8, 0.000148070848), ('m', 3, 22, 4.4068705e-05), ('main', 2, 15, 5.2001072e-05), ('matched', 5, 37, 7.932367e-06), ('max', 1, 8, 0.000148070848), ('metavar', 1, 8, 0.000148070848), ('min', 1, 8, 0.000148070848), ('minimum', 2, 15, 5.2001072e-05), ('missing', 4, 30, 0.000104002144), ('model', 3, 22, 4.4068705e-05), ('name', 10, 72, 0.000472416516), ('no_validate_world', 1, 8, 0.000148070848), ('ok', 5, 37, 7.932367e-06), ('os', 3, 22, 4.4068705e-05), ('p', 4, 30, 0.000104002144), ('parent', 2, 15, 5.2001072e-05), ('parse', 1, 8, 0.000148070848), ('parse_args', 1, 8, 0.000148070848), ('parser', 4, 30, 0.000104002144), ('path', 5, 37, 7.932367e-06), ('patterns', 2, 15, 5.2001072e-05), ('plugin', 3, 22, 4.4068705e-05), ('print', 3, 22, 4.4068705e-05), ('proc', 7, 51, 0.000184207186), ('r', 2, 15, 5.2001072e-05), ('read_text', 1, 8, 0.000148070848), ('readme', 3, 22, 4.4068705e-05), ('rel', 5, 37, 7.932367e-06), ('render_text', 2, 15, 5.2001072e-05), ('required', 2, 15, 5.2001072e-05), ('resolve', 2, 15, 5.2001072e-05), ('results', 2, 15, 5.2001072e-05), ('returncode', 4, 30, 0.000104002144), ('rgb', 7, 51, 0.000184207186), ('robot_visual_colours', 2, 15, 5.2001072e-05), ('root', 21, 150, 0.001285043434), ('run', 3, 22, 4.4068705e-05), ('s', 3, 22, 4.4068705e-05), ('setdefault', 1, 8, 0.000148070848), ('shutil', 3, 22, 4.4068705e-05), ('spec', 4, 29, 0.000140138481), ('split', 1, 8, 0.000148070848), ('splitlines', 1, 8, 0.000148070848), ('st_size', 2, 15, 5.2001072e-05), ('startswith', 1, 8, 0.000148070848), ('stat', 2, 15, 5.2001072e-05), ('status', 4, 29, 0.000140138481), ('stderr', 2, 15, 5.2001072e-05), ('stdout', 1, 8, 0.000148070848), ('str', 16, 114, 0.001048835176), ('strict', 3, 22, 4.4068705e-05), ('strip', 2, 15, 5.2001072e-05), ('subprocess', 2, 15, 5.2001072e-05), ('sum', 1, 8, 0.000148070848), ('sys', 2, 15, 5.2001072e-05), ('t', 2, 15, 5.2001072e-05), ('tail', 3, 22, 4.4068705e-05), ('text', 5, 37, 7.932367e-06), ('timeout', 2, 15, 5.2001072e-05), ('tool', 3, 22, 4.4068705e-05), ('tree', 2, 15, 5.2001072e-05), ('tuple', 1, 8, 0.000148070848), ('util', 1, 8, 0.000148070848), ('validate_world', 2, 15, 5.2001072e-05), ('validator', 3, 22, 4.4068705e-05), ('visual', 3, 22, 4.4068705e-05), ('visuals', 3, 22, 4.4068705e-05), ('w', 3, 22, 4.4068705e-05), ('which', 3, 22, 4.4068705e-05), ('world', 8, 58, 0.000280276963), ('wrong', 3, 22, 4.4068705e-05)], [('root', 21), ('checks', 20), ('str', 16), ('FAIL', 13), ('Check', 11), ('PASS', 11), ('Path', 11), ('WARN', 11), ('group', 11), ('detail', 10)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('OSError', 1), ('ParseError', 1), ('SystemExit', 1), ('TimeoutExpired', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1)], (84, 4, 13), True), [(1, 1, 32, 4, 6, 216, 5, 2, 5, 228), (2, 37, 3, 3, 6, 25, 5, 1, 4, 263), (3, 43, 1, 3, 4, 9, 3, 1, 5, 281), (4, 47, 0, 8, 8, 0, 5, 5, 4, 295), (5, 55, 62, 5, 7, 426, 5, 3, 4, 733), (6, 122, 1, 5, 5, 6, 3, 3, 4, 749), (7, 128, 1, 5, 26, 7, 3, 3, 5, 767), (8, 134, 5, 4, 16, 40, 5, 2, 5, 819), (9, 143, 9, 3, 13, 62, 4, 1, 4, 890), (10, 155, 1, 6, 7, 5, 3, 5, 4, 907)], [(28, 487, 1, 3, 83, 8, 3, 1, 5, 2958), (29, 491, 6, 5, 9, 39, 5, 3, 5, 3010), (30, 502, 3, 5, 9, 21, 5, 3, 4, 3043), (31, 510, 1, 3, 9, 6, 3, 1, 4, 3057), (32, 514, 11, 3, 3, 69, 4, 1, 5, 3136), (33, 528, 11, 3, 33, 72, 4, 1, 5, 3218), (34, 542, 37, 3, 13, 224, 4, 1, 4, 3451), (35, 582, 52, 13, 4, 363, 5, 5, 5, 3829), (36, 647, 29, 16, 84, 208, 5, 5, 5, 4052), (37, 692, 27, 0, 0, 188, 5, 0, 0, 4245)], (), (), [(1, 0, 0, 0.0, 1320.0, 0.0, 0.0), (2, 0, 0, 0.0, 660.0, 0.0, 0.0), (4, 0, 0, 0.0, 330.0, 0.0, 0.0), (8, 0, 0, 0.0, 165.0, 0.0, 0.0), (16, 0, 0, 0.0, 82.5, 0.0, 0.0), (32, 0, 0, 0.0, 41.25, 0.0, 0.0), (64, 4, 295, 4.609375, 25.234375, 4.609375, 0.0), (128, 6, 749, 5.8515625, 16.1640625, 1.2421875, 1.269491525424), (256, 18, 1443, 5.63671875, 10.79296875, -0.21484375, 0.963284379172), (718, 37, 4245, 5.912256267409, 7.75069637883, 0.275537517409, 1.048882608771)], [(7.757660167131, 1148, 4422, 28, 600, 27, -0.016713091922, 0.997850232891, 1), (7.778551532033, 1196, 4389, 32, 588, 31, 0.004178272981, 1.000537441777, 1), (7.778551532033, 1346, 4239, 41, 541, 40, 0.004178272981, 1.000537441777, 1), (7.771587743733, 1300, 4280, 39, 554, 38, -0.00278551532, 0.999641705482, 1), (7.774373259053, 1320, 4262, 37, 554, 36, 0.0, 1.0, 1), (7.774373259053, 1320, 4262, 37, 554, 36, 0.0, 1.0, 1), (7.995821727019, 1544, 4197, 81, 470, 80, 0.221448467967, 1.028484414188, 1), (7.66713091922, 1140, 4365, 21, 601, 20, -0.107242339833, 0.986205661053, 1), (7.792479108635, 1310, 4285, 38, 555, 37, 0.018105849582, 1.002328914368, 1), (7.774373259053, 1320, 4262, 37, 554, 36, 0.0, 1.0, 1), (7.8356545961, 1356, 4270, 37, 554, 36, 0.061281337047, 1.007882479398, 1), (7.764623955432, 1316, 4259, 37, 554, 36, -0.009749303621, 0.998745969187, 1), (7.774373259053, 1320, 4262, 37, 554, 36, 0.0, 1.0, 1), (7.774373259053, 1320, 4262, 37, 554, 36, 0.0, 1.0, 1), (7.792479108635, 1320, 4275, 37, 554, 36, 0.018105849582, 1.002328914368, 1), (7.778551532033, 1320, 4265, 37, 554, 36, 0.004178272981, 1.000537441777, 1), (7.782729805014, 1320, 4268, 37, 554, 36, 0.008356545961, 1.001074883554, 1), (7.452646239554, 1089, 4262, 37, 554, 36, -0.321727019499, 0.95861698316, 1), (8.096100278552, 1551, 4262, 37, 554, 36, 0.321727019499, 1.04138301684, 1), (5.935933147632, 0, 4262, 37, 554, 36, -1.838440111421, 0.763525618058, 1), (7.774373259053, 1320, 4262, 37, 554, 36, 0.0, 1.0, 1), (7.774373259053, 1320, 4262, 37, 554, 36, 0.0, 1.0, 1), (7.727019498607, 1288, 4260, 38, 554, 37, -0.047353760446, 0.993908993192, 1), (7.235376044568, 1166, 4029, 40, 545, 39, -0.538997214485, 0.930670010749, 1), (7.270310192024, 1124, 3798, 40, 504, 39, -0.504063067029, 0.935163510905, 1), (7.235376044568, 1166, 4029, 40, 545, 39, -0.538997214485, 0.930670010749, 1), (6.222841225627, 1370, 3098, 59, 380, 58, -1.551532033426, 0.800429953422, 1), (7.009749303621, 1386, 3647, 63, 450, 62, -0.764623955432, 0.901648154783, 1), (7.431754874652, 1380, 3956, 51, 512, 50, -0.342618384401, 0.955929774274, 1), (7.888579387187, 880, 1952, 23, 266, 22, 0.114206128134, 1.014690075242, 1), (7.590529247911, 726, 1999, 13, 296, 12, -0.183844011142, 0.976352561806, 1), (8.456824512535, 788, 2248, 9, 326, 8, 0.682451253482, 1.087782156933, 1), (8.122562674095, 770, 2146, 10, 315, 9, 0.348189415042, 1.044786814762, 1)], 0.6107434329284556, [], [(7.754532775453, -0.0198404836, 0.997447963593), (7.818181818182, 0.043808559129, 1.005634995603)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (7.622688214069, 5.174469203066, 5.202465398381, 5.025799752082, 5.202465398381, 5.817416309268, 5.913954913803, 6.234463080858, 6.616755954816, 4.701430040845, 4.781557082609, 19.408121055678, 4.692741566437, 3361.070678535174, 4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(4.252130682174, 1.630404425901, 3.222841225627, 1.414546757435, 73.169335022357), (0.72009725599, 1.106758830146, -0.309192200557, 0.960229308492, 12.391208387146), (0.760487228135, 1.11274689098, -0.268802228412, 0.965424579004, 13.086226396776), (0.505612576324, 1.074960162265, -0.523676880223, 0.932640630598, 8.700423094629), (0.760487228135, 1.11274689098, -0.268802228412, 0.965424579004, 13.086226396776), (1.647673857661, 1.244277744488, 0.618384401114, 1.079541383017, 28.352656470368), (1.786949623678, 1.264926230125, 0.757660167131, 1.097456108922, 30.749270296677), (2.249345166853, 1.33347920244, 1.220055710306, 1.156932998925, 38.706028200025), (2.800877200279, 1.415247205563, 1.771587743733, 1.227875313508, 48.196618952211), (0.037646002508, 1.005581250524, -0.991643454039, 0.872447151559, 0.647800638229), (0.153244888302, 1.022719493603, -0.876044568245, 0.887316374059, 2.636990114066), (21.254916197494, 4.151171552472, 20.225626740947, 3.60157649588, 365.74795093823), (0.025111183566, 1.003722886817, -1.004178272981, 0.870834826227, 0.432105393861), (4842.254916197494, 718.893959211947, 4841.225626740948, 623.715872447152, 83324.00829360238), (0.040431517828, 1.005994220237, -0.988857938719, 0.872805446077, 0.695732914755), (598.254916197494, 89.69495675876, 597.225626740947, 77.819777857399, 10294.583507403117), (2.449090632172, 1.363092691489, 1.419801175626, 1.182625805106, 42.143185701419), (24.254916197494, 4.595939933093, 23.225626740947, 3.987459691867, 417.371012756938), (1.126782492759, 1.167052408206, 0.097493036212, 1.012540308133, 19.38932075997), (-5.870431991921, 0.129672489801, -6.899721448468, 0.112504478681, -101.016557873823), (0.104838908447, 1.015543010512, -0.9244505481, 0.881090022656, 1.804035150589), (0.019218597424, 1.002849274818, -1.010070859123, 0.870076876236, 0.330707614289), (-4.94424814791, 0.266984919287, -5.973537604457, 0.231637405948, -85.079075928864), (-0.510324248919, 0.924341303405, -1.539613705466, 0.801962980916, -8.781500083184), (-5.945361966623, 0.118563661965, -6.97465142317, 0.102866405977, -102.305929445858), (1.979150180781, 1.293421140305, 0.949860724234, 1.12217843067, 34.056597376985), (-1.472593310173, 0.781679019373, -2.50188276672, 0.678188493998, -25.339925161621), (0.037646002508, 1.005581250524, -0.991643454039, 0.872447151559, 0.647800638229), (-6.707437799998, 0.005581250524, -7.736727256545, 0.004842319921, -115.419492064818), (0.491684999722, 1.072895313701, -0.537604456825, 0.930849158008, 8.460761711998), (1.254916197494, 1.186049014992, 0.225626740947, 1.029021855966, 21.594205480175), (0.0, 1.0, -1.029289456547, 0.867604831637, 0.0), (0.00278551532, 1.000412969713, -1.026503941226, 0.867963126155, 0.047932276526), (0.435776669888, 1.06460656126, -0.593512786659, 0.923657796342, 7.498708656262), (-0.424755749412, 0.937027357725, -1.454045205959, 0.812969462938, -7.30906410325), (0.117028987895, 1.017350264477, -0.912260468651, 0.882658004928, 2.013798225568), (-0.149010983907, 0.977908208664, -1.178300440454, 0.848437886735, -2.564134411302), (0.152263316386, 1.022573969552, -0.877026140161, 0.88719011669, 2.620099531505), (0.121880812774, 1.018069577242, -0.907408643773, 0.883282084158, 2.097286910775), (0.0, 1.0, -1.029289456547, 0.867604831637, 0.0), (0.118854667432, 1.017620932654, -0.910434789115, 0.882892837946, 2.045213948088), (-0.288570643003, 0.957217634139, -1.31786009955, 0.830486644307, -4.965633380939), (0.228275469108, 1.03384323691, -0.801013987439, 0.896967387499, 3.928092884478), (-0.15750412887, 0.976649047887, -1.186793585417, 0.847345432761, -2.71028179379), (0.092653593457, 1.013736462907, -0.93663586309, 0.879522653225, 1.594354060915), (-0.014538473218, 0.99784458227, -1.043827929765, 0.865734780801, -0.250173500568), (-0.146929002471, 0.978216875168, -1.176218459018, 0.848705687285, -2.528308325846), (0.212411400053, 1.031491291476, -0.816878056494, 0.894926828276, 3.655108945308), (0.172801912976, 1.025618942334, -0.856487543571, 0.889831949788, 2.973521278643), (0.158849406816, 1.023550397811, -0.870440049731, 0.888037270565, 2.733430915973), (0.19707867481, 1.029218121017, -0.832210781737, 0.892954614603, 3.391268204292), (0.170808028319, 1.025323336718, -0.858481428228, 0.889575480927, 2.939211135014), (0.290845648221, 1.043119649323, -0.738443808325, 0.905015647729, 5.004780959279), (-6.686970240576, 0.008615691611, -7.716259697123, 0.007475015669, -115.067292703047), (0.232103237456, 1.03441072702, -0.79718621909, 0.89745974466, 3.99395992518), (-6.722930859202, 0.003284309573, -7.752220315749, 0.002849482854, -115.686091782503), (-5.324541704921, 0.210604069449, -6.353831161468, 0.182721108217, -91.623048529806), (-0.719959631908, 0.893261573468, -1.749249088454, 0.774998057057, -12.388840194979), (-6.658682846018, 0.012809471167, -7.687972302565, 0.011113559075, -114.580532063726)], [(82.884477207213, 1.772681749895, -28.784133177389, 0.868527897893), (82.131415982723, 1.765661416482, -29.537194401879, 0.865088275738), (83.17769237595, 1.775415217214, -28.490918008651, 0.869867164022), (200.55717355848, 2.869672983902, 88.888563173879, 1.406000284313), (144.275553475717, 2.344993548647, 32.606943091116, 1.148932862596), (66.731415982723, 1.622096549461, -44.937194401879, 0.794748468735), (66.731415982723, 1.622096549461, -44.937194401879, 0.794748468735), (106.674312918656, 1.994459970698, -4.994297465945, 0.977188446762), (98.764746985081, 1.920723880994, -12.90386339952, 0.941061346681), (89.051457875514, 1.830172773243, -22.617152509088, 0.896695705036), (76.208520857169, 1.710445854724, -35.460089527433, 0.838035334177), (-81.114733810244, 0.243816495264, -192.783344194845, 0.119458232204), (-100.81228135932, 0.060188196918, -212.480891743922, 0.029489291098), (-107.027636942068, 0.002246203559, -218.69624732667, 0.001100530569)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.067027705798, 0.067027705798, 6.951263537906, 390.268292682927, 6.951263537906), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.153563910039, 0.220591615838, 6.6627933213, 256.142857142857, 6.6627933213), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.117138236356, 0.337729852194, 6.640957079824, 326.52, 6.640957079824), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.106564137146, 0.44429398934, 6.293204321459, 248.333333333333, 6.293204321459), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.052012346162, 0.496306335502, 5.528912397019, 358.625, 5.528912397019), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.034880113754, 0.531186449256, 4.94367478941, 442.8, 4.94367478941), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.052715346657, 0.583901795913, 5.336801285357, 340.666666666667, 5.336801285357), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.037533975659, 0.621435771572, 6.649769354192, 178.333333333333, 6.649769354192), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.010431871517, 0.631867643088, 4.928479743281, 101.0, 4.928479743281), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.071502070803, 0.703369713891, 6.080536101083, 271.6, 6.080536101083), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.296630286109, 1.0, 5.321822685799, 40.083333333333, 5.321822685799)], [('Check', 33, 0.045961002786, 4.443445914465, (33, 22, 139.580565583634, 0.025005475741), 0.14155814241, 0.030277641617, 7.781032078103, 0.00665881905, 1.000856508792, 6.748264499571, 0.003180697065, 0.00665881905, 7.843795620438, 0.069422361385, 1.008929640895, 6.788085771794, 0.043001969288, 0.069422361385), ('FAIL', 19, 0.026462395543, 5.239912520379, (18, 6, 103.174759326113, 0.018483475336), 0.096112230094, 0.020557289099, 7.783821478382, 0.009448219329, 1.001215303024, 6.747130562041, 0.002046759535, 0.009448219329, 7.815450643777, 0.041077384724, 1.005283690833, 6.747305510425, 0.002221707919, 0.041077384724), ('Optional', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.781032078103, 0.00665881905, 1.000856508792, 6.74308999687, -0.001993805636, 0.00665881905, 7.751048951049, -0.023324308004, 0.996999847161, 6.734185324556, -0.01089847795, -0.023324308004), ('PASS', 13, 0.018105849582, 5.787400315682, (13, 2, 80.401398916968, 0.01440369024), 0.072631981547, 0.015535136798, 7.783821478382, 0.009448219329, 1.001215303024, 6.746341431773, 0.001257629266, 0.009448219329, 7.748936170213, -0.02543708884, 0.996728084954, 6.736382627783, -0.008701174723, -0.02543708884), ('Path', 12, 0.016713091922, 5.902877533102, (12, 1, 79.463898916968, 0.014235739684), 0.068382667174, 0.014626257835, 7.783821478382, 0.009448219329, 1.001215303024, 6.746173559913, 0.001089757407, 0.009448219329, 7.777620396601, 0.003247137548, 1.000417671938, 6.735083262681, -0.010000539825, 0.003247137548), ('WARN', 14, 0.019498607242, 5.680485111765, (14, 3, 82.801398916968, 0.014833643661), 0.076774054808, 0.016421078134, 7.783821478382, 0.009448219329, 1.001215303024, 6.746496363775, 0.001412561269, 0.009448219329, 7.816761363636, 0.042388104583, 1.005452285756, 6.737846384011, -0.007237418495, 0.042388104583), ('action', 4, 0.005571030641, 7.487840033823, (2, 3, 10.412801999445, 0.001865424937), 0.028914625114, 0.006184502296, 7.786610878661, 0.012237619608, 1.001574097255, 6.74377371374, -0.001310088766, 0.012237619608, 7.8081232493, 0.033749990247, 1.0043411847, 6.732862933377, -0.012220869129, 0.033749990247), ('add_argument', 5, 0.006963788301, 7.165911938936, (3, 3, 17.364065537351, 0.003110724747), 0.03458935694, 0.007398261487, 7.754532775453, -0.0198404836, 0.997447963593, 6.74428212096, -0.000801681546, -0.0198404836, 7.802244039271, 0.027870780218, 1.003584955248, 6.732050926176, -0.01303287633, 0.027870780218), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.775453277545, 0.001080018492, 1.000138920329, 6.74377371374, -0.001310088766, 0.001080018492, 7.738095238095, -0.036278020958, 0.995333640443, 6.732862933377, -0.012220869129, -0.036278020958), ('append', 22, 0.030640668524, 5.028408415186, (22, 17, 81.206317689531, 0.014547889231), 0.106795816915, 0.022842384166, 7.793584379358, 0.019211120306, 1.002471082834, 6.747433012532, 0.002349210026, 0.019211120306, 7.836206896552, 0.061833637499, 1.007953520553, 6.754449992292, 0.009366189786, 0.061833637499), ('arg', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.775453277545, 0.001080018492, 1.000138920329, 6.74308999687, -0.001993805636, 0.001080018492, 7.770629370629, -0.003743888424, 0.999518432123, 6.734185324556, -0.01089847795, -0.003743888424), ('args', 7, 0.009749303621, 6.680485111765, (7, 0, 48.658844765343, 0.008717098668), 0.045144729721, 0.009655933062, 7.758716875872, -0.015656383181, 0.99798615494, 6.745024197634, -5.9604872e-05, -0.015656383181, 7.760900140647, -0.013473118406, 0.998266983337, 6.731585511038, -0.013498291468, -0.013473118406), ('argv', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.754532775453, -0.0198404836, 0.997447963593, 6.74308999687, -0.001993805636, -0.0198404836, 7.770629370629, -0.003743888424, 0.999518432123, 6.734185324556, -0.01089847795, -0.003743888424), ('attrib', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.755927475593, -0.01844578346, 0.997627360709, 6.74308999687, -0.001993805636, -0.01844578346, 7.770629370629, -0.003743888424, 0.999518432123, 6.734185324556, -0.01089847795, -0.003743888424), ('b', 7, 0.009749303621, 6.680485111765, (6, 5, 26.735860409146, 0.004789656111), 0.045144729721, 0.009655933062, 7.783821478382, 0.009448219329, 1.001215303024, 6.745024197634, -5.9604872e-05, 0.009448219329, 7.815752461322, 0.041379202269, 1.00532251294, 6.731585511038, -0.013498291468, 0.041379202269), ('base', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.774058577406, -0.000314681647, 0.999959523213, 6.74308999687, -0.001993805636, -0.000314681647, 7.772027972028, -0.002345287025, 0.999698331049, 6.734185324556, -0.01089847795, -0.002345287025), ('bool', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.775453277545, 0.001080018492, 1.000138920329, 6.74377371374, -0.001310088766, 0.001080018492, 7.773109243697, -0.001264015355, 0.999837412572, 6.732862933377, -0.012220869129, -0.001264015355), ('c', 6, 0.008356545961, 6.902877533102, (5, 2, 29.680054151625, 0.00531710035), 0.039983649859, 0.008552038056, 7.797768479777, 0.023395220724, 1.003009274181, 6.744687273059, -0.000396529447, 0.023395220724, 7.794943820225, 0.020570561172, 1.002645944629, 6.731647477201, -0.013436325305, 0.020570561172), ('cand', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.776847977685, 0.002474718632, 1.000318317445, 6.74377371374, -0.001310088766, 0.002474718632, 7.773109243697, -0.001264015355, 0.999837412572, 6.732862933377, -0.012220869129, -0.001264015355), ('candidates', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.778242677824, 0.003869418771, 1.000497714561, 6.74377371374, -0.001310088766, 0.003869418771, 7.805322128852, 0.030948869799, 1.00398088293, 6.732862933377, -0.012220869129, 0.030948869799), ('check', 10, 0.013927576602, 6.165911938936, (10, 1, 65.561371841155, 0.011745140065), 0.059524853427, 0.012731674411, 7.778242677824, 0.003869418771, 1.000497714561, 6.745788837085, 0.000705034578, 0.003869418771, 7.806497175141, 0.032123916088, 1.004132026469, 6.733029712319, -0.012054090187, 0.032123916088), ('checks', 43, 0.059888579387, 4.061575279121, (42, 23, 202.479437424789, 0.036273636228), 0.168602488154, 0.03606211289, 7.778242677824, 0.003869418771, 1.000497714561, 6.748804313737, 0.003720511231, 0.003869418771, 7.946666666667, 0.172293407614, 1.022161710259, 6.826936892481, 0.081853089975, 0.172293407614), ('colour', 7, 0.009749303621, 6.680485111765, (7, 1, 45.374247894103, 0.008128672142), 0.045144729721, 0.009655933062, 7.758716875872, -0.015656383181, 0.99798615494, 6.745024197634, -5.9604872e-05, -0.015656383181, 7.770745428973, -0.00362783008, 0.999533360445, 6.731585511038, -0.013498291468, -0.00362783008), ('counts', 10, 0.013927576602, 6.165911938936, (9, 2, 57.485108303249, 0.010298299589), 0.059524853427, 0.012731674411, 7.785216178522, 0.010842919469, 1.001394700139, 6.745788837085, 0.000705034578, 0.010842919469, 7.799435028249, 0.025061769196, 1.003223638531, 6.733029712319, -0.012054090187, 0.025061769196), ('detail', 10, 0.013927576602, 6.165911938936, (10, 0, 69.512635379061, 0.012452998097), 0.059524853427, 0.012731674411, 7.781032078103, 0.00665881905, 1.000856508792, 6.745788837085, 0.000705034578, 0.00665881905, 7.727401129944, -0.046972129109, 0.993958081566, 6.733029712319, -0.012054090187, -0.046972129109), ('diffuse', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.758716875872, -0.015656383181, 0.99798615494, 6.74377371374, -0.001310088766, -0.015656383181, 7.774509803922, 0.000136544869, 1.000017563457, 6.732862933377, -0.012220869129, 0.000136544869), ('exc', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.76290097629, -0.011472282763, 0.998524346287, 6.74377371374, -0.001310088766, -0.011472282763, 7.724089635854, -0.050283623199, 0.993532131591, 6.732862933377, -0.012220869129, -0.050283623199), ('expected', 5, 0.006963788301, 7.165911938936, (5, 1, 30.471720818291, 0.005458925263), 0.03458935694, 0.007398261487, 7.760111576011, -0.014261683042, 0.998165552056, 6.74428212096, -0.000801681546, -0.014261683042, 7.771388499299, -0.002984759754, 0.999616077122, 6.732050926176, -0.01303287633, -0.002984759754), ('failed', 5, 0.006963788301, 7.165911938936, (5, 1, 28.742554151625, 0.005149149794), 0.03458935694, 0.007398261487, 7.797768479777, 0.023395220724, 1.003009274181, 6.74428212096, -0.000801681546, 0.023395220724, 7.784011220196, 0.009637961143, 1.001239709083, 6.732050926176, -0.01303287633, 0.009637961143), ('found', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.758716875872, -0.015656383181, 0.99798615494, 6.74308999687, -0.001993805636, -0.015656383181, 7.751048951049, -0.023324308004, 0.996999847161, 6.734185324556, -0.01089847795, -0.023324308004), ('g', 6, 0.008356545961, 6.902877533102, (5, 5, 19.784596871239, 0.003544356301), 0.039983649859, 0.008552038056, 7.785216178522, 0.010842919469, 1.001394700139, 6.744687273059, -0.000396529447, 0.010842919469, 7.813202247191, 0.038828988138, 1.00499448468, 6.731647477201, -0.013436325305, 0.038828988138), ('get', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.776847977685, 0.002474718632, 1.000318317445, 6.74377371374, -0.001310088766, 0.002474718632, 7.773109243697, -0.001264015355, 0.999837412572, 6.732862933377, -0.012220869129, -0.001264015355), ('group', 13, 0.018105849582, 5.787400315682, (13, 2, 81.463898916968, 0.014594034202), 0.072631981547, 0.015535136798, 7.779637377964, 0.005264118911, 1.000677111676, 6.746341431773, 0.001257629266, 0.005264118911, 7.787234042553, 0.0128607835, 1.001654253413, 6.736382627783, -0.008701174723, 0.0128607835), ('help', 5, 0.006963788301, 7.165911938936, (2, 4, 11.566648153291, 0.002072133313), 0.03458935694, 0.007398261487, 7.765690376569, -0.008682882484, 0.998883140519, 6.74428212096, -0.000801681546, -0.008682882484, 7.820476858345, 0.046103599292, 1.005930201414, 6.732050926176, -0.01303287633, 0.046103599292), ('hint', 5, 0.006963788301, 7.165911938936, (5, 0, 34.756317689531, 0.006226499049), 0.03458935694, 0.007398261487, 7.778242677824, 0.003869418771, 1.000497714561, 6.74428212096, -0.000801681546, 0.003869418771, 7.774193548387, -0.000179710666, 0.999976884225, 6.732050926176, -0.01303287633, -0.000179710666), ('is_file', 10, 0.013927576602, 6.165911938936, (10, 1, 64.761371841155, 0.011601822257), 0.059524853427, 0.012731674411, 7.781032078103, 0.00665881905, 1.000856508792, 6.745788837085, 0.000705034578, 0.00665881905, 7.823446327684, 0.049073068631, 1.00631215752, 6.733029712319, -0.012054090187, 0.049073068631), ('join', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.757322175732, -0.017051083321, 0.997806757824, 6.74308999687, -0.001993805636, -0.017051083321, 7.732867132867, -0.041506126186, 0.994661161125, 6.734185324556, -0.01089847795, -0.041506126186), ('len', 4, 0.005571030641, 7.487840033823, (4, 1, 23.520457280385, 0.004213625453), 0.028914625114, 0.006184502296, 7.776847977685, 0.002474718632, 1.000318317445, 6.74377371374, -0.001310088766, 0.002474718632, 7.764705882353, -0.0096673767, 0.998756507261, 6.732862933377, -0.012220869129, -0.0096673767), ('line', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.796373779637, 0.022000520584, 1.002829877066, 6.74308999687, -0.001993805636, 0.022000520584, 7.791608391608, 0.017235132555, 1.002216916011, 6.734185324556, -0.01089847795, 0.017235132555), ('lines', 6, 0.008356545961, 6.902877533102, (6, 1, 37.756317689531, 0.006763940826), 0.039983649859, 0.008552038056, 7.778242677824, 0.003869418771, 1.000497714561, 6.744687273059, -0.000396529447, 0.003869418771, 7.790730337079, 0.016357078026, 1.002103973849, 6.731647477201, -0.013436325305, 0.016357078026), ('link', 7, 0.009749303621, 6.680485111765, (7, 1, 45.374247894103, 0.008128672142), 0.045144729721, 0.009655933062, 7.758716875872, -0.015656383181, 0.99798615494, 6.745024197634, -5.9604872e-05, -0.015656383181, 7.770745428973, -0.00362783008, 0.999533360445, 6.731585511038, -0.013498291468, -0.00362783008), ('list', 12, 0.016713091922, 5.902877533102, (12, 6, 60.124247894103, 0.010771094212), 0.068382667174, 0.014626257835, 7.779637377964, 0.005264118911, 1.000677111676, 6.746173559913, 0.001089757407, 0.005264118911, 7.718130311615, -0.056242947438, 0.99276559723, 6.735083262681, -0.010000539825, -0.056242947438), ('m', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.757322175732, -0.017051083321, 0.997806757824, 6.74308999687, -0.001993805636, -0.017051083321, 7.79020979021, 0.015836531157, 1.002037017085, 6.734185324556, -0.01089847795, 0.015836531157), ('matched', 6, 0.008356545961, 6.902877533102, (6, 1, 37.422984356197, 0.006704225073), 0.039983649859, 0.008552038056, 7.757322175732, -0.017051083321, 0.997806757824, 6.744687273059, -0.000396529447, -0.017051083321, 7.724719101124, -0.049654157929, 0.993613098281, 6.731647477201, -0.013436325305, -0.049654157929), ('minimum', 3, 0.004178272981, 7.902877533102, (3, 1, 16.302527075812, 0.002920553041), 0.022887983066, 0.004895473597, 7.757322175732, -0.017051083321, 0.997806757824, 6.74308999687, -0.001993805636, -0.017051083321, 7.724475524476, -0.049897734577, 0.99358176757, 6.734185324556, -0.01089847795, -0.049897734577), ('missing', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.757322175732, -0.017051083321, 0.997806757824, 6.74377371374, -0.001310088766, -0.017051083321, 7.756302521008, -0.018070738045, 0.99767560195, 6.732862933377, -0.012220869129, -0.018070738045), ('model', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.757322175732, -0.017051083321, 0.997806757824, 6.74308999687, -0.001993805636, -0.017051083321, 7.738461538462, -0.035911720591, 0.995380756828, 6.734185324556, -0.01089847795, -0.035911720591), ('name', 12, 0.016713091922, 5.902877533102, (12, 2, 75.679302045728, 0.013557739528), 0.068382667174, 0.014626257835, 7.781032078103, 0.00665881905, 1.000856508792, 6.746173559913, 0.001089757407, 0.00665881905, 7.770538243626, -0.003835015427, 0.999506710663, 6.735083262681, -0.010000539825, -0.003835015427), ('ok', 5, 0.006963788301, 7.165911938936, (5, 0, 34.756317689531, 0.006226499049), 0.03458935694, 0.007398261487, 7.778242677824, 0.003869418771, 1.000497714561, 6.74428212096, -0.000801681546, 0.003869418771, 7.776998597475, 0.002625338423, 1.000337691327, 6.732050926176, -0.01303287633, 0.002625338423), ('os', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.761506276151, -0.012866982902, 0.998344949172, 6.74308999687, -0.001993805636, -0.012866982902, 7.755244755245, -0.019128503808, 0.997539543939, 6.734185324556, -0.01089847795, -0.019128503808), ('p', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.760111576011, -0.014261683042, 0.998165552056, 6.74377371374, -0.001310088766, -0.014261683042, 7.775910364146, 0.001537105093, 1.000197714342, 6.732862933377, -0.012220869129, 0.001537105093), ('parser', 7, 0.009749303621, 6.680485111765, (5, 3, 31.266592613163, 0.005601324366), 0.045144729721, 0.009655933062, 7.760111576011, -0.014261683042, 0.998165552056, 6.745024197634, -5.9604872e-05, -0.014261683042, 7.794655414909, 0.020282155856, 1.002608847708, 6.731585511038, -0.013498291468, 0.020282155856), ('path', 10, 0.013927576602, 6.165911938936, (9, 5, 46.706317689531, 0.008367308794), 0.059524853427, 0.012731674411, 7.783821478382, 0.009448219329, 1.001215303024, 6.745788837085, 0.000705034578, 0.009448219329, 7.774011299435, -0.000361959618, 0.999953441955, 6.733029712319, -0.012054090187, -0.000361959618), ('plugin', 4, 0.005571030641, 7.487840033823, (4, 1, 22.853790613718, 0.004094193947), 0.028914625114, 0.006184502296, 7.797768479777, 0.023395220724, 1.003009274181, 6.74377371374, -0.001310088766, 0.023395220724, 7.789915966387, 0.015542707334, 1.001999223193, 6.732862933377, -0.012220869129, 0.015542707334), ('print', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.760111576011, -0.014261683042, 0.998165552056, 6.74308999687, -0.001993805636, -0.014261683042, 7.753846153846, -0.020527105207, 0.997359645013, 6.734185324556, -0.01089847795, -0.020527105207), ('proc', 8, 0.011142061281, 6.487840033823, (8, 1, 52.32551143201, 0.009373971951), 0.050106161865, 0.01071712574, 7.76290097629, -0.011472282763, 0.998524346287, 6.745312630125, 0.000228827618, -0.011472282763, 7.777464788732, 0.003091529679, 1.000397656451, 6.731817504412, -0.013266298094, 0.003091529679), ('r', 7, 0.009749303621, 6.680485111765, (6, 5, 26.735860409146, 0.004789656111), 0.045144729721, 0.009655933062, 7.78940027894, 0.015027019887, 1.001932891487, 6.745024197634, -5.9604872e-05, 0.015027019887, 7.824191279887, 0.049818020835, 1.006407979032, 6.731585511038, -0.013498291468, 0.049818020835), ('readme', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.760111576011, -0.014261683042, 0.998165552056, 6.74308999687, -0.001993805636, -0.014261683042, 7.772027972028, -0.002345287025, 0.999698331049, 6.734185324556, -0.01089847795, -0.002345287025), ('rel', 9, 0.012534818942, 6.317915032381, (9, 4, 44.356317689531, 0.007946312735), 0.054893043072, 0.011740984002, 7.779637377964, 0.005264118911, 1.000677111676, 6.745564805114, 0.000481002608, 0.005264118911, 7.809590973202, 0.035217714149, 1.004529974697, 6.732308038576, -0.01277576393, 0.035217714149), ('returncode', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.781032078103, 0.00665881905, 1.000856508792, 6.74377371374, -0.001310088766, 0.00665881905, 7.791316526611, 0.016943267558, 1.002179374079, 6.732862933377, -0.012220869129, 0.016943267558), ('rgb', 8, 0.011142061281, 6.487840033823, (8, 1, 51.658844765343, 0.009254540445), 0.050106161865, 0.01071712574, 7.778242677824, 0.003869418771, 1.000497714561, 6.745312630125, 0.000228827618, 0.003869418771, 7.778873239437, 0.004499980384, 1.000578822271, 6.731817504412, -0.013266298094, 0.004499980384), ('root', 23, 0.032033426184, 4.964278077766, (23, 2, 151.176534296029, 0.027082861751), 0.110226229975, 0.023576109655, 7.783821478382, 0.009448219329, 1.001215303024, 6.74752450437, 0.002440701863, 0.009448219329, 7.807194244604, 0.032820985551, 1.004221688933, 6.757046075386, 0.01196227288, 0.032820985551), ('run', 4, 0.005571030641, 7.487840033823, (4, 1, 24.520457280385, 0.004392772712), 0.028914625114, 0.006184502296, 7.757322175732, -0.017051083321, 0.997806757824, 6.74377371374, -0.001310088766, -0.017051083321, 7.763305322129, -0.011067936924, 0.998576356376, 6.732862933377, -0.012220869129, -0.011067936924), ('s', 6, 0.008356545961, 6.902877533102, (4, 3, 23.666290613718, 0.004239751095), 0.039983649859, 0.008552038056, 7.799163179916, 0.024789920863, 1.003188671297, 6.744687273059, -0.000396529447, 0.024789920863, 7.789325842697, 0.014952583644, 1.001923316922, 6.731647477201, -0.013436325305, 0.014952583644), ('shutil', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.778242677824, 0.003869418771, 1.000497714561, 6.74308999687, -0.001993805636, 0.003869418771, 7.774825174825, 0.000451915772, 1.000058128901, 6.734185324556, -0.01089847795, 0.000451915772), ('spec', 4, 0.005571030641, 7.487840033823, (4, 0, 27.805054151625, 0.004981199239), 0.028914625114, 0.006184502296, 7.76429567643, -0.010077582623, 0.998703743403, 6.74377371374, -0.001310088766, -0.010077582623, 7.756302521008, -0.018070738045, 0.99767560195, 6.732862933377, -0.012220869129, -0.018070738045), ('st_size', 3, 0.004178272981, 7.902877533102, (3, 1, 15.902527075812, 0.002848894138), 0.022887983066, 0.004895473597, 7.776847977685, 0.002474718632, 1.000318317445, 6.74308999687, -0.001993805636, 0.002474718632, 7.8, 0.025626740947, 1.003296309566, 6.734185324556, -0.01089847795, 0.025626740947), ('stat', 3, 0.004178272981, 7.902877533102, (3, 1, 15.902527075812, 0.002848894138), 0.022887983066, 0.004895473597, 7.775453277545, 0.001080018492, 1.000138920329, 6.74308999687, -0.001993805636, 0.001080018492, 7.8, 0.025626740947, 1.003296309566, 6.734185324556, -0.01089847795, 0.025626740947), ('status', 5, 0.006963788301, 7.165911938936, (5, 1, 28.742554151625, 0.005149149794), 0.03458935694, 0.007398261487, 7.782426778243, 0.00805351919, 1.001035905908, 6.74428212096, -0.000801681546, 0.00805351919, 7.784011220196, 0.009637961143, 1.001239709083, 6.732050926176, -0.01303287633, 0.009637961143), ('str', 21, 0.029247910864, 5.095522611044, (18, 5, 123.720216606498, 0.022164137694), 0.103302074872, 0.022095113344, 7.778242677824, 0.003869418771, 1.000497714561, 6.747337160717, 0.002253358211, 0.003869418771, 7.810616929699, 0.036243670646, 1.004661941154, 6.751958449588, 0.006874647082, 0.036243670646), ('strict', 4, 0.005571030641, 7.487840033823, (4, 1, 21.791290613718, 0.003903849985), 0.028914625114, 0.006184502296, 7.775453277545, 0.001080018492, 1.000138920329, 6.74377371374, -0.001310088766, 0.001080018492, 7.761904761905, -0.012468497148, 0.99839620549, 6.732862933377, -0.012220869129, -0.012468497148), ('subprocess', 4, 0.005571030641, 7.487840033823, (4, 2, 20.902527075812, 0.003744630433), 0.028914625114, 0.006184502296, 7.758716875872, -0.015656383181, 0.99798615494, 6.74377371374, -0.001310088766, -0.015656383181, 7.767507002801, -0.006866256252, 0.999116809031, 6.732862933377, -0.012220869129, -0.006866256252), ('tail', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.776847977685, 0.002474718632, 1.000318317445, 6.74308999687, -0.001993805636, 0.002474718632, 7.801398601399, 0.027025342346, 1.003476208492, 6.734185324556, -0.01089847795, 0.027025342346), ('text', 5, 0.006963788301, 7.165911938936, (5, 0, 34.756317689531, 0.006226499049), 0.03458935694, 0.007398261487, 7.776847977685, 0.002474718632, 1.000318317445, 6.74428212096, -0.000801681546, 0.002474718632, 7.774193548387, -0.000179710666, 0.999976884225, 6.732050926176, -0.01303287633, -0.000179710666), ('tool', 4, 0.005571030641, 7.487840033823, (4, 1, 23.253790613718, 0.004165852851), 0.028914625114, 0.006184502296, 7.776847977685, 0.002474718632, 1.000318317445, 6.74377371374, -0.001310088766, 0.002474718632, 7.770308123249, -0.004065135804, 0.999477110801, 6.732862933377, -0.012220869129, -0.004065135804), ('tuple', 3, 0.004178272981, 7.902877533102, (3, 2, 12.034596871239, 0.002155965043), 0.022887983066, 0.004895473597, 7.781032078103, 0.00665881905, 1.000856508792, 6.74308999687, -0.001993805636, 0.00665881905, 7.748251748252, -0.026121510801, 0.996640049309, 6.734185324556, -0.01089847795, -0.026121510801), ('validator', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.778242677824, 0.003869418771, 1.000497714561, 6.74308999687, -0.001993805636, 0.003869418771, 7.772027972028, -0.002345287025, 0.999698331049, 6.734185324556, -0.01089847795, -0.002345287025), ('visual', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.755927475593, -0.01844578346, 0.997627360709, 6.74308999687, -0.001993805636, -0.01844578346, 7.773426573427, -0.000946685626, 0.999878229975, 6.734185324556, -0.01089847795, -0.000946685626), ('visuals', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.753138075314, -0.021235183739, 0.997268566477, 6.74308999687, -0.001993805636, -0.021235183739, 7.751048951049, -0.023324308004, 0.996999847161, 6.734185324556, -0.01089847795, -0.023324308004), ('w', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.757322175732, -0.017051083321, 0.997806757824, 6.74308999687, -0.001993805636, -0.017051083321, 7.772027972028, -0.002345287025, 0.999698331049, 6.734185324556, -0.01089847795, -0.002345287025), ('which', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.776847977685, 0.002474718632, 1.000318317445, 6.74308999687, -0.001993805636, 0.002474718632, 7.774825174825, 0.000451915772, 1.000058128901, 6.734185324556, -0.01089847795, 0.000451915772), ('world', 8, 0.011142061281, 6.487840033823, (8, 0, 55.610108303249, 0.009962398478), 0.050106161865, 0.01071712574, 7.778242677824, 0.003869418771, 1.000497714561, 6.745312630125, 0.000228827618, 0.003869418771, 7.774647887324, 0.000274628271, 1.000035324812, 6.731817504412, -0.013266298094, 0.000274628271), ('wrong', 3, 0.004178272981, 7.902877533102, (3, 0, 20.853790613718, 0.003735899429), 0.022887983066, 0.004895473597, 7.758716875872, -0.015656383181, 0.99798615494, 6.74308999687, -0.001993805636, -0.015656383181, 7.756643356643, -0.01772990241, 0.997719442865, 6.734185324556, -0.01089847795, -0.01772990241)], (83, (0.005435487473, -0.000179710666, -0.056242947438, 0.172293407614), (-0.000970022676, 0.002474718632, -0.021235183739, 0.024789920863)), ((0, 21, 21, 11, 29, 1), ([], ['Optional', 'PASS', 'allow_unbuilt', 'args', 'detail', 'exc', 'found', 'join', 'list', 'matched', 'minimum', 'missing', 'model', 'os', 'print', 'run', 'spec', 'strict', 'tuple', 'visuals', 'wrong'], ['arg', 'argv', 'attrib', 'base', 'bool', 'cand', 'colour', 'expected', 'get', 'hint', 'len', 'link', 'name', 'path', 'readme', 'subprocess', 'text', 'tool', 'validator', 'visual', 'w'], ['Path', 'diffuse', 'failed', 'ok', 'p', 'proc', 'rgb', 'shutil', 'status', 'which', 'world'], ['Check', 'FAIL', 'WARN', 'action', 'add_argument', 'append', 'b', 'c', 'candidates', 'check', 'counts', 'g', 'group', 'help', 'is_file', 'line', 'lines', 'm', 'parser', 'plugin', 'r', 'rel', 'returncode', 'root', 's', 'st_size', 'stat', 'str', 'tail'], ['checks']), [('checks', 43, 4.061575279121, 202.479437424789, 0.172293407614, 0.003869418771), ('Check', 33, 4.443445914465, 139.580565583634, 0.069422361385, 0.00665881905), ('root', 23, 4.964278077766, 151.176534296029, 0.032820985551, 0.009448219329), ('append', 22, 5.028408415186, 81.206317689531, 0.061833637499, 0.019211120306), ('str', 21, 5.095522611044, 123.720216606498, 0.036243670646, 0.003869418771), ('FAIL', 19, 5.239912520379, 103.174759326113, 0.041077384724, 0.009448219329), ('WARN', 14, 5.680485111765, 82.801398916968, 0.042388104583, 0.009448219329), ('PASS', 13, 5.787400315682, 80.401398916968, -0.02543708884, 0.009448219329), ('group', 13, 5.787400315682, 81.463898916968, 0.0128607835, 0.005264118911), ('Path', 12, 5.902877533102, 79.463898916968, 0.003247137548, 0.009448219329)], [('Optional', 3, 7.902877533102, 20.853790613718, -0.023324308004, 0.00665881905), ('arg', 3, 7.902877533102, 20.853790613718, -0.003743888424, 0.001080018492), ('argv', 3, 7.902877533102, 20.853790613718, -0.003743888424, -0.0198404836), ('attrib', 3, 7.902877533102, 20.853790613718, -0.003743888424, -0.01844578346), ('base', 3, 7.902877533102, 20.853790613718, -0.002345287025, -0.000314681647), ('found', 3, 7.902877533102, 20.853790613718, -0.023324308004, -0.015656383181), ('join', 3, 7.902877533102, 20.853790613718, -0.041506126186, -0.017051083321), ('line', 3, 7.902877533102, 20.853790613718, 0.017235132555, 0.022000520584), ('m', 3, 7.902877533102, 20.853790613718, 0.015836531157, -0.017051083321), ('minimum', 3, 7.902877533102, 16.302527075812, -0.049897734577, -0.017051083321)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-zstd inventory")
 if any("identifier-zstd" in t for t in md_texts): p.append("md identifier-zstd anchor divergence")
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
  self.assertTrue(problems(src,["identifier-zstd"]))
if __name__=="__main__": unittest.main()
