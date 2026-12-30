import ast,collections,math,os,unittest
# Distinct case-sensitively; BROTLI-model context-modeled insert-and-copy profile.
# Prefix rule: command crossing k counted in first prefix >= its end position; header labelled separately.
# Eight-context variant parity = literal position index parity. Header unattributed in spectrum shares.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 7896, 10.99721448468, 4.252130682174, 1.630404425901, 0.613344753065, 3053.029829800603, 3910, 3986, 0.495187436677, 0.504812563323, 5.551532033426, 81, 470, 80, 470, 80, 470, 248, 10, 0.125, 70, 0.875, 1.0, 1.0, 5.109756097561, 5.3875, 5744, -2152, 7975, 79, 5782, -2114, 5744, -2152, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605, 6.770194986072, 4849, 6.898328690808, 28, 6.782729805014, 8.532033426184, 8.994428969359, 9.545961002786, 8.392757660167, 7.505571030641, 7.25069637883, 7.505571030641, 7.465181058496), [(2536, 1.473134328358, -2536), (2507, 1.46520690295, -2507), (2690, 1.516711486746, -2690), (2507, 1.46520690295, -2507), (1870, 1.310321938268, -1870), (1770, 1.288932419197, -1770), (1438, 1.222669557138, -1438), (1042, 1.152028012839, -1042), (3026, 1.62135523614, -3026), (2943, 1.594185342217, -2943), (3026.0, 1.62135523614, -3026.0), (2700, 1.519630484988, -2700), (2152, 1.374651810585, -2152), (2152, 1.374651810585, -2152), (3053.029829800603, 1.630404425901, -3053.029829800603), (3051.029829800603, 1.629731396195, -3051.029829800603), (3035, 1.624357128163, -3035), (3024, 1.620689655172, -3024), (1294.582755900785, 1.196106791622, -1294.582755900785), (2244, 1.397027600849, -2244), (2977.755493535626, 1.605450885905, -2977.755493535626), (3039.230876850457, 1.625772154242, -3039.230876850457), (3419.442640524726, 1.763855428611, -3419.442640524726), (1632, 1.260536398467, -1632)], ([(0, 17, 0.20987654321), (1, 12, 0.148148148148), (2, 8, 0.098765432099), (3, 4, 0.049382716049), (4, 6, 0.074074074074), (5, 3, 0.037037037037), (6, 4, 0.049382716049), (7, 3, 0.037037037037), (8, 5, 0.061728395062), (9, 1, 0.012345679012), (10, 1, 0.012345679012), (11, 5, 0.061728395062), (12, 2, 0.024691358025), (13, 2, 0.024691358025), (14, 1, 0.012345679012), (17, 1, 0.012345679012), (19, 1, 0.012345679012), (21, 1, 0.012345679012), (25, 1, 0.012345679012), (26, 1, 0.012345679012), (29, 1, 0.012345679012), (31, 1, 0.012345679012)], [(2, 45, 0.5625), (3, 16, 0.2), (4, 9, 0.1125), (5, 5, 0.0625), (6, 2, 0.025), (8, 1, 0.0125), (13, 1, 0.0125), (16, 1, 0.0125)], [(1, 3, 0.0375), (2, 3, 0.0375), (3, 5, 0.0625), (4, 6, 0.075), (5, 5, 0.0625), (6, 3, 0.0375), (7, 3, 0.0375), (8, 5, 0.0625), (9, 3, 0.0375), (10, 3, 0.0375), (11, 1, 0.0125), (12, 1, 0.0125), (13, 2, 0.025), (14, 2, 0.025), (16, 1, 0.0125), (17, 2, 0.025), (18, 1, 0.0125), (22, 2, 0.025), (23, 1, 0.0125), (25, 1, 0.0125), (26, 1, 0.0125), (27, 1, 0.0125), (28, 1, 0.0125), (31, 1, 0.0125), (32, 2, 0.025), (33, 1, 0.0125), (35, 1, 0.0125), (41, 1, 0.0125), (45, 1, 0.0125), (49, 1, 0.0125), (61, 2, 0.025), (67, 1, 0.0125), (77, 1, 0.0125), (81, 1, 0.0125), (83, 1, 0.0125), (84, 1, 0.0125), (94, 2, 0.025), (98, 1, 0.0125), (101, 1, 0.0125), (104, 1, 0.0125), (105, 1, 0.0125), (111, 1, 0.0125), (116, 1, 0.0125), (117, 1, 0.0125)], (5.802469135802, 3.0, 6.97158209206, 0, 31), (3.1, 2.0, 2.194310825749, 2, 16), (28.4875, 11.5, 33.823066740761, 1, 117), (1, 4, 80, 385), (0.002127659574, 0.008510638298, 0.170212765957, 0.81914893617), [([(0, 172, 0.994219653179), (1, 1, 0.005780346821)], 0.5, 1.0), ([(0, 169, 0.976878612717), (2, 4, 0.023121387283)], 1.0, 2.0), ([(0, 120, 0.693641618497), (4, 2, 0.011560693642), (5, 5, 0.028901734104), (6, 46, 0.265895953757)], 1.0, 5.5375), ([(0, 10, 0.057803468208), (4, 1, 0.005780346821), (5, 2, 0.011560693642), (6, 13, 0.075144508671), (7, 34, 0.196531791908), (8, 95, 0.549132947977), (9, 18, 0.104046242775)], 1.0, 6.971428571429)], [(3, 1, 0.022727272727), (5, 13, 0.295454545455), (6, 30, 0.681818181818)], [(0, 85, 0.643939393939), (4, 1, 0.007575757576), (5, 14, 0.106060606061), (6, 32, 0.242424242424)], [((0, 2), 12, 3), ((0, 3), 1, 6), ((0, 4), 2, 6), ((0, 5), 1, 6), ((0, 8), 1, 6), ((1, 2), 4, 5), ((1, 3), 4, 5), ((1, 5), 2, 6), ((1, 6), 1, 6), ((1, 13), 1, 6), ((2, 2), 3, 5), ((2, 3), 3, 5), ((2, 4), 1, 6), ((2, 5), 1, 6), ((3, 2), 3, 5), ((3, 3), 1, 6), ((4, 0), 1, 6), ((4, 2), 3, 5), ((4, 3), 1, 6), ((4, 4), 1, 6), ((5, 2), 2, 6), ((5, 4), 1, 6), ((6, 2), 3, 5), ((6, 5), 1, 6), ((7, 2), 2, 5), ((7, 4), 1, 6), ((8, 2), 3, 5), ((8, 4), 2, 5), ((9, 3), 1, 6), ((10, 3), 1, 6), ((11, 2), 3, 5), ((11, 3), 2, 5), ((12, 2), 1, 6), ((12, 4), 1, 6), ((13, 2), 2, 5), ((14, 6), 1, 6), ((17, 3), 1, 6), ((19, 3), 1, 6), ((21, 2), 1, 6), ((25, 2), 1, 6), ((26, 2), 1, 6), ((29, 16), 1, 6), ((31, 2), 1, 6)], [(0, 4, 5), (1, 4, 5), (2, 2, 6), (4, 3, 5), (5, 2, 6), (6, 3, 5), (7, 3, 5), (8, 4, 5), (9, 2, 6), (10, 3, 5), (11, 5, 4), (12, 1, 6), (13, 3, 5), (14, 1, 6), (15, 1, 6), (16, 2, 6), (17, 2, 5), (19, 1, 6), (20, 2, 5), (21, 1, 6), (25, 2, 5), (26, 1, 6), (28, 1, 6), (29, 1, 6), (30, 1, 6), (31, 1, 6), (34, 1, 6), (35, 2, 5), (36, 1, 6), (38, 1, 6), (44, 1, 6), (48, 1, 6), (52, 1, 6), (64, 2, 5), (70, 1, 6), (80, 1, 6), (84, 1, 6), (86, 1, 6), (87, 1, 6), (97, 2, 5), (101, 1, 6), (104, 1, 6), (107, 1, 6), (108, 1, 6), (114, 1, 6), (119, 1, 6), (120, 1, 6)], [[('PASS', 1, 1)], [('SystemExit', 1, 2), ('__class__', 1, 2), ('candidates', 1, 2), ('exc', 1, 2)], [('checks', 6, 4), ('group', 5, 4), ('FAIL', 4, 5), ('WARN', 4, 5), ('rel', 3, 5), ('allow_unbuilt', 2, 6), ('detail', 2, 6), ('exc', 2, 6), ('failed', 2, 6), ('missing', 2, 6)], [('root', 18, 4), ('str', 14, 5), ('checks', 12, 5), ('name', 8, 6), ('PASS', 7, 6), ('Path', 7, 6), ('FAIL', 6, 6), ('WARN', 6, 6), ('check', 6, 6), ('detail', 6, 6)]], [[('PASS', 1, 1)], [('SystemExit', 1, 2), ('__class__', 1, 2), ('candidates', 1, 2), ('exc', 1, 2)], [('COLOUR_GROUPS', 1, 6), ('COLOUR_MIN_COUNT', 1, 6), ('Check', 1, 6), ('ET', 1, 6), ('Iterable', 1, 6), ('ModuleNotFoundError', 1, 6), ('PASS', 1, 6), ('Path', 1, 6), ('REQUIRED_FILES', 1, 6), ('REQUIRED_MODULES', 1, 6)], [('ArgumentParser', 1, 9), ('COLOUR_GROUPS', 1, 9), ('COLOUR_MIN_COUNT', 1, 9), ('ET', 1, 9), ('ImportError', 1, 9), ('OSError', 1, 9), ('ParseError', 1, 9), ('REQUIRED_FILES', 1, 9), ('REQUIRED_MODULES', 1, 9), ('TOOLS', 1, 9)]], (22, 27, 14, 17), True), [(1, 1, 31, 2, 1, (0, 2, 2, 2, 2, 2, 2, 2, 2, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 3, 3, 3, 3, 3, 3, 3), 6, 5, 185, 196), (2, 34, 0, 3, 6, (), 6, 6, 0, 208), (3, 37, 3, 3, 6, (3, 3, 3), 6, 5, 24, 243), (4, 43, 1, 3, 4, (3,), 5, 5, 8, 261), (5, 47, 0, 8, 8, (), 6, 4, 0, 271), (6, 55, 13, 2, 4, (3, 2, 3, 3, 2, 3, 2, 2, 3, 3, 2, 3, 3), 5, 5, 87, 368), (7, 70, 13, 2, 2, (3, 3, 3, 3, 3, 3, 2, 1, 3, 3, 3, 3, 3), 5, 6, 90, 469), (8, 85, 4, 2, 2, (2, 3, 3, 3), 5, 5, 28, 507), (9, 91, 25, 2, 10, (3, 3, 3, 3, 3, 2, 3, 3, 3, 2, 3, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 3), 6, 5, 163, 681), (10, 118, 0, 4, 7, (), 6, 5, 0, 692)], [(72, 615, 0, 2, 10, (), 3, 5, 0, 3478), (73, 617, 7, 2, 3, (2, 3, 3, 3, 3, 2, 3), 5, 5, 50, 3538), (74, 626, 5, 2, 4, (3, 3, 3, 3, 3), 6, 5, 40, 3589), (75, 633, 1, 13, 4, (3,), 6, 5, 9, 3609), (76, 647, 29, 16, 84, (3, 3, 3, 3, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3), 6, 6, 192, 3813), (77, 692, 0, 2, 17, (), 3, 5, 0, 3821), (78, 694, 8, 2, 14, (3, 2, 3, 3, 3, 3, 3, 3), 5, 5, 50, 3881), (79, 704, 2, 2, 27, (3, 3), 5, 6, 15, 3907), (80, 708, 5, 2, 22, (3, 3, 3, 3, 3), 6, 5, 32, 3950), (81, 715, 4, 0, 0, (3, 3, 1, 2), 6, 0, 24, 3980)], (), (), [(1, 0, 0, 0.0, 3910.0, 0.0, 0.0), (2, 0, 0, 0.0, 1955.0, 0.0, 0.0), (4, 0, 0, 0.0, 977.5, 0.0, 0.0), (8, 0, 0, 0.0, 488.75, 0.0, 0.0), (16, 0, 0, 0.0, 244.375, 0.0, 0.0), (32, 0, 0, 0.0, 122.1875, 0.0, 0.0), (64, 5, 271, 4.234375, 65.328125, 4.234375, 0.0), (128, 11, 709, 5.5390625, 36.0859375, 1.3046875, 1.308118081181), (256, 25, 1365, 5.33203125, 20.60546875, -0.20703125, 0.962623413258), (718, 81, 3980, 5.543175487465, 10.988857938719, 0.211144237465, 1.039599212301)], [(10.697771587744, 3540, 4141, 64, 532, 63, -0.299442896936, 0.972771023303, 1), (10.825905292479, 3654, 4119, 72, 512, 71, -0.171309192201, 0.984422492401, 1), (11.721448467967, 4450, 3966, 89, 449, 88, 0.724233983287, 1.065856129686, 1), (11.025069637883, 3910, 4006, 83, 470, 82, 0.027855153203, 1.002532928065, 1), (10.99721448468, 3910, 3986, 81, 470, 80, 0.0, 1.0, 1), (10.99721448468, 3910, 3986, 81, 470, 80, 0.0, 1.0, 1), (10.820334261838, 3728, 4041, 37, 554, 36, -0.176880222841, 0.983915906788, 1), (10.766016713092, 3588, 4142, 21, 601, 20, -0.231197771588, 0.978976697062, 1), (10.972144846797, 3882, 3996, 80, 474, 79, -0.025069637883, 0.997720364742, 1), (10.930362116992, 3882, 3966, 77, 474, 76, -0.066852367688, 0.993920972644, 1), (11.016713091922, 3910, 4000, 81, 470, 80, 0.019498607242, 1.001773049645, 1), (8.321727019499, 1834, 4141, 81, 470, 80, -2.675487465181, 0.756712259372, 1), (10.059888579387, 3218, 4005, 81, 470, 80, -0.937325905292, 0.914766970618, 1), (14.561281337047, 6678, 3777, 81, 470, 80, 3.564066852368, 1.324088145897, 1), (10.954038997214, 3894, 3971, 81, 470, 80, -0.043175487465, 0.996073961499, 1), (10.981894150418, 3902, 3983, 81, 470, 80, -0.015320334262, 0.998606889564, 1), (11.037604456825, 3926, 3999, 81, 470, 80, 0.040389972145, 1.003672745694, 1), (9.788300835655, 3042, 3986, 81, 470, 80, -1.208913649025, 0.890070921986, 1), (12.206128133705, 4778, 3986, 81, 470, 80, 1.208913649025, 1.109929078014, 1), (5.551532033426, 0, 3986, 81, 470, 80, -5.445682451253, 0.504812563323, 1), (10.99721448468, 3910, 3986, 81, 470, 80, 0.0, 1.0, 1), (10.99721448468, 3910, 3986, 81, 470, 80, 0.0, 1.0, 1), (10.908077994429, 3854, 3978, 86, 459, 85, -0.089136490251, 0.991894630193, 1), (9.83704735376, 3270, 3793, 89, 452, 88, -1.160167130919, 0.894503546099, 1), (10.05317577548, 3240, 3566, 87, 414, 86, -0.9440387092, 0.914156561144, 1), (9.83704735376, 3270, 3793, 89, 452, 88, -1.160167130919, 0.894503546099, 1), (9.733983286908, 3982, 3007, 92, 319, 91, -1.263231197772, 0.885131712259, 1), (10.224233983287, 3870, 3471, 114, 354, 113, -0.772980501393, 0.929711246201, 1), (10.75069637883, 3940, 3779, 114, 393, 113, -0.24651810585, 0.977583586626, 1), (12.715877437326, 2752, 1813, 38, 238, 37, 1.718662952646, 1.156281661601, 1), (12.470752089136, 2636, 1841, 38, 248, 37, 1.473537604457, 1.13399189463, 1), (14.431754874652, 3088, 2093, 28, 288, 27, 3.434540389972, 1.312310030395, 1), (14.08356545961, 3066, 1990, 35, 266, 34, 3.08635097493, 1.280648429585, 1)], 0.6107434329284556, [], [(10.979079497908, -0.018134986772, 0.998350947252), (10.808959156785, -0.188255327894, 0.982881544399)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (5.174469203066, 5.202465398381, 5.025799752082, 5.202465398381, 5.817416309268, 5.913954913803, 6.234463080858, 6.616755954816, 4.701430040845, 4.781557082609, 19.408121055678, 4.692741566437, 3361.070678535174, 4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.72009725599, 1.106758830146, -3.532033426184, 0.678824721378, 12.391208387146), (0.760487228135, 1.11274689098, -3.491643454039, 0.682497467072, 13.086226396776), (0.505612576324, 1.074960162265, -3.74651810585, 0.659321175279, 8.700423094629), (0.760487228135, 1.11274689098, -3.491643454039, 0.682497467072, 13.086226396776), (1.647673857661, 1.244277744488, -2.604456824513, 0.763171225937, 28.352656470368), (1.786949623678, 1.264926230125, -2.465181058496, 0.775835866261, 30.749270296677), (2.249345166853, 1.33347920244, -2.00278551532, 0.817882472138, 38.706028200025), (2.800877200279, 1.415247205563, -1.451253481894, 0.868034447822, 48.196618952211), (0.037646002508, 1.005581250524, -4.214484679666, 0.616767983789, 0.647800638229), (0.153244888302, 1.022719493603, -4.098885793872, 0.627279635258, 2.636990114066), (21.254916197494, 4.151171552472, 17.00278551532, 2.54609929078, 365.74795093823), (0.025111183566, 1.003722886817, -4.227019498607, 0.61562816616, 0.432105393861), (4842.254916197494, 718.893959211947, 4838.00278551532, 440.929837892604, 83324.00829360238), (0.040431517828, 1.005994220237, -4.211699164345, 0.617021276596, 0.695732914755), (598.254916197494, 89.69495675876, 594.00278551532, 55.013931104357, 10294.583507403117), (2.449090632172, 1.363092691489, -1.803040050001, 0.836045750266, 42.143185701419), (24.254916197494, 4.595939933093, 20.00278551532, 2.818895643364, 417.371012756938), (1.126782492759, 1.167052408206, -3.125348189415, 0.715805471125, 19.38932075997), (-5.870431991921, 0.129672489801, -10.122562674095, 0.079533941236, -101.016557873823), (0.104838908447, 1.015543010512, -4.147291773726, 0.622877977009, 1.804035150589), (0.019218597424, 1.002849274818, -4.23291208475, 0.615092340824, 0.330707614289), (-4.94424814791, 0.266984919287, -9.196378830084, 0.163753799392, -85.079075928864), (-0.510324248919, 0.924341303405, -4.762454931093, 0.566939888485, -8.781500083184), (-5.945361966623, 0.118563661965, -10.197492648796, 0.07272039997, -102.305929445858), (1.979150180781, 1.293421140305, -2.272980501393, 0.793313069909, 34.056597376985), (-1.472593310173, 0.781679019373, -5.724723992346, 0.479438725113, -25.339925161621), (0.037646002508, 1.005581250524, -4.214484679666, 0.616767983789, 0.647800638229), (-6.707437799998, 0.005581250524, -10.959568482172, 0.003423230724, -115.419492064818), (0.491684999722, 1.072895313701, -3.760445682451, 0.658054711246, 8.460761711998), (1.254916197494, 1.186049014992, -2.99721448468, 0.727456940223, 21.594205480175), (0.0, 1.0, -4.252130682174, 0.613344753065, 0.0), (0.00278551532, 1.000412969713, -4.249345166853, 0.613598045871, 0.047932276526), (0.435776669888, 1.06460656126, -3.816354012285, 0.652970848427, 7.498708656262), (-0.424755749412, 0.937027357725, -4.676886431586, 0.574720813339, -7.30906410325), (0.117028987895, 1.017350264477, -4.135101694278, 0.623986446746, 2.013798225568), (-0.149010983907, 0.977908208664, -4.401141666081, 0.599794868763, -2.564134411302), (0.152263316386, 1.022573969552, -4.099867365788, 0.627190378846, 2.620099531505), (0.121880812774, 1.018069577242, -4.1302498694, 0.624427633456, 2.097286910775), (0.0, 1.0, -4.252130682174, 0.613344753065, 0.0), (0.118854667432, 1.017620932654, -4.133276014742, 0.624152459652, 2.045213948088), (-0.288570643003, 0.957217634139, -4.540701325177, 0.58710441344, -4.965633380939), (0.228275469108, 1.03384323691, -4.023855213066, 0.63410232485, 3.928092884478), (-0.15750412887, 0.976649047887, -4.409634811044, 0.599022569107, -2.71028179379), (0.092653593457, 1.013736462907, -4.159477088717, 0.621769940514, 1.594354060915), (-0.014538473218, 0.99784458227, -4.266669155392, 0.612022738909, -0.250173500568), (-0.146929002471, 0.978216875168, -4.399059684645, 0.599984187744, -2.528308325846), (0.212411400053, 1.031491291476, -4.039719282121, 0.632659771459, 3.655108945308), (0.172801912976, 1.025618942334, -4.079328769198, 0.629057996924, 2.973521278643), (0.158849406816, 1.023550397811, -4.093281275358, 0.627789265995, 2.733430915973), (0.19707867481, 1.029218121017, -4.055052007363, 0.631265534285, 3.391268204292), (0.170808028319, 1.025323336718, -4.081322653855, 0.628876688771, 2.939211135014), (0.290845648221, 1.043119649323, -3.961285033952, 0.639791963731, 5.004780959279), (-6.686970240576, 0.008615691611, -10.93910092275, 0.005284389243, -115.067292703047), (0.232103237456, 1.03441072702, -4.020027444717, 0.634450391932, 3.99395992518), (-6.722930859202, 0.003284309573, -10.975061541376, 0.002014414044, -115.686091782503), (-5.324541704921, 0.210604069449, -9.576672387094, 0.129172900971, -91.623048529806), (-0.719959631908, 0.893261573468, -4.972090314081, 0.547877299201, -12.388840194979), (-6.658682846018, 0.012809471167, -10.910813528192, 0.00785662193, -114.580532063726)], [(82.884477207213, 1.772681749895, -1853.896532428145, 0.093027616265), (82.131415982723, 1.765661416482, -1854.649593652634, 0.092659199947), (83.17769237595, 1.775415217214, -1853.603317259407, 0.093171064432), (200.55717355848, 2.869672983902, -1736.223836076877, 0.150596031785), (144.275553475717, 2.344993548647, -1792.50545615964, 0.123061660673), (66.731415982723, 1.622096549461, -1870.049593652634, 0.085125136171), (66.731415982723, 1.622096549461, -1870.049593652634, 0.085125136171), (106.674312918656, 1.994459970698, -1830.106696716701, 0.10466619675), (98.764746985081, 1.920723880994, -1838.016262650276, 0.100796639985), (89.051457875514, 1.830172773243, -1847.729551759843, 0.096044656892), (76.208520857169, 1.710445854724, -1860.572488778188, 0.08976157205), (-81.114733810244, 0.243816495264, -2017.895743445601, 0.012795115289), (-100.81228135932, 0.060188196918, -2037.593290994678, 0.003158584155), (-107.027636942068, 0.002246203559, -2043.808646577426, 0.000117877314)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.079013588324, 0.079013588324, 7.658536585366, 390.268292682927, 7.658536585366), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.179479114243, 0.258492702567, 7.27806122449, 256.142857142857, 7.27806122449), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.125041939272, 0.383534641839, 6.625555555556, 326.52, 6.625555555556), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.108041048869, 0.491575690708, 5.963265669516, 248.333333333333, 5.963265669516), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.052278915515, 0.543854606222, 5.19391025641, 358.625, 5.19391025641), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.036130682771, 0.579985288994, 4.786111111111, 442.8, 4.786111111111), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.05306285729, 0.633048146284, 5.020757020757, 340.666666666667, 5.020757020757), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.035228988425, 0.668277134709, 5.833333333333, 178.333333333333, 5.833333333333), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.010405133367, 0.678682268076, 4.594444444444, 101.0, 4.594444444444), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.066519879215, 0.745202147291, 5.287, 271.6, 5.287), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.254797852709, 1.0, 4.272433192686, 40.083333333333, 4.272433192686)], [('Check', 33, 0.045961002786, 4.443445914465, (33, 27, 125.866666666667, 0.015940560621), 0.14155814241, 0.030277641617, 11.008368200837, 0.011153716157, 1.001014231028, 6.748264499571, 0.003180697065, 0.011153716157, 11.348905109489, 0.351690624809, 1.031979973229, 6.788085771794, 0.043001969288, 0.351690624809), ('FAIL', 19, 0.026462395543, 5.239912520379, (18, 9, 80.933333333333, 0.010249915569), 0.096112230094, 0.020557289099, 11.005578800558, 0.008364315878, 1.000760584954, 6.747130562041, 0.002046759535, 0.008364315878, 11.153075822604, 0.155861337924, 1.014172801498, 6.747305510425, 0.002221707919, 0.155861337924), ('Optional', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.001394700139, 0.00418021546, 1.000380115843, 6.74308999687, -0.001993805636, 0.00418021546, 10.98041958042, -0.01679490426, 0.998472803792, 6.734185324556, -0.01089847795, -0.01679490426), ('PASS', 13, 0.018105849582, 5.787400315682, (13, 4, 61.75, 0.0078204154), 0.072631981547, 0.015535136798, 11.005578800558, 0.008364315878, 1.000760584954, 6.746341431773, 0.001257629266, 0.008364315878, 11.072340425532, 0.075125940852, 1.006831360883, 6.736382627783, -0.008701174723, 0.075125940852), ('Path', 12, 0.016713091922, 5.902877533102, (12, 4, 66.5, 0.008421985816), 0.068382667174, 0.014626257835, 11.001394700139, 0.00418021546, 1.000380115843, 6.746173559913, 0.001089757407, 0.00418021546, 11.06657223796, 0.069357753281, 1.006306847373, 6.735083262681, -0.010000539825, 0.069357753281), ('WARN', 14, 0.019498607242, 5.680485111765, (14, 4, 67.2, 0.008510638298), 0.076774054808, 0.016421078134, 11.005578800558, 0.008364315878, 1.000760584954, 6.746496363775, 0.001412561269, 0.008364315878, 11.041193181818, 0.043978697139, 1.003999076057, 6.737846384011, -0.007237418495, 0.043978697139), ('action', 4, 0.005571030641, 7.487840033823, (2, 3, 11.538461538462, 0.001461304653), 0.028914625114, 0.006184502296, 11.022315202232, 0.025100717552, 1.002282461398, 6.74377371374, -0.001310088766, 0.025100717552, 11.021008403361, 0.023793918682, 1.00216363141, 6.732862933377, -0.012220869129, 0.023793918682), ('add_argument', 5, 0.006963788301, 7.165911938936, (3, 4, 17.038461538462, 0.002157859871), 0.03458935694, 0.007398261487, 11.004184100418, 0.006969615739, 1.000633761917, 6.74428212096, -0.000801681546, 0.006969615739, 11.022440392707, 0.025225908027, 1.002293845233, 6.732050926176, -0.01303287633, 0.025225908027), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (4, 0, 28, 0.003546099291), 0.028914625114, 0.006184502296, 11.005578800558, 0.008364315878, 1.000760584954, 6.74377371374, -0.001310088766, 0.008364315878, 10.974789915966, -0.022424568713, 0.997960886482, 6.732862933377, -0.012220869129, -0.022424568713), ('append', 22, 0.030640668524, 5.028408415186, (22, 18, 83.033333333333, 0.010515873016), 0.106795816915, 0.022842384166, 11.008368200837, 0.011153716157, 1.001014231028, 6.747433012532, 0.002349210026, 0.011153716157, 11.172413793103, 0.175199308424, 1.015931244104, 6.754449992292, 0.009366189786, 0.175199308424), ('arg', 3, 0.004178272981, 7.902877533102, (3, 1, 20.0, 0.002532928065), 0.022887983066, 0.004895473597, 10.998605299861, 0.001390815181, 1.000126469769, 6.74308999687, -0.001993805636, 0.001390815181, 10.962237762238, -0.034976722442, 0.996819492564, 6.734185324556, -0.01089847795, -0.034976722442), ('args', 7, 0.009749303621, 6.680485111765, (7, 2, 39.5, 0.005002532928), 0.045144729721, 0.009655933062, 11.001394700139, 0.00418021546, 1.000380115843, 6.745024197634, -5.9604872e-05, 0.00418021546, 11.002812939522, 0.005598454842, 1.000509079354, 6.731585511038, -0.013498291468, 0.005598454842), ('argv', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.0, 0.00278551532, 1.000253292806, 6.74308999687, -0.001993805636, 0.00278551532, 10.983216783217, -0.013997701463, 0.998727159365, 6.734185324556, -0.01089847795, -0.013997701463), ('attrib', 3, 0.004178272981, 7.902877533102, (3, 2, 18.0, 0.002279635258), 0.022887983066, 0.004895473597, 10.984658298466, -0.012556186214, 0.9988582394, 6.74308999687, -0.001993805636, -0.012556186214, 10.974825174825, -0.022389309854, 0.997964092645, 6.734185324556, -0.01089847795, -0.022389309854), ('b', 7, 0.009749303621, 6.680485111765, (6, 5, 29.5, 0.003736068896), 0.045144729721, 0.009655933062, 10.962343096234, -0.034871388445, 0.996829070808, 6.745024197634, -5.9604872e-05, -0.034871388445, 11.005625879044, 0.008411394364, 1.000764865901, 6.731585511038, -0.013498291468, 0.008411394364), ('base', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.002789400279, 0.005574915599, 1.00050693888, 6.74308999687, -0.001993805636, 0.005574915599, 10.962237762238, -0.034976722442, 0.996819492564, 6.734185324556, -0.01089847795, -0.034976722442), ('bool', 4, 0.005571030641, 7.487840033823, (4, 0, 28, 0.003546099291), 0.028914625114, 0.006184502296, 11.002789400279, 0.005574915599, 1.00050693888, 6.74377371374, -0.001310088766, 0.005574915599, 11.014005602241, 0.016791117561, 1.001526851876, 6.732862933377, -0.012220869129, 0.016791117561), ('c', 6, 0.008356545961, 6.902877533102, (5, 3, 28.0, 0.003546099291), 0.039983649859, 0.008552038056, 11.05160390516, 0.054389420481, 1.004945745175, 6.744687273059, -0.000396529447, 0.054389420481, 11.025280898876, 0.028066414197, 1.002552138474, 6.731647477201, -0.013436325305, 0.028066414197), ('cand', 4, 0.005571030641, 7.487840033823, (4, 1, 27.0, 0.003419452888), 0.028914625114, 0.006184502296, 10.998605299861, 0.001390815181, 1.000126469769, 6.74377371374, -0.001310088766, 0.001390815181, 10.991596638655, -0.005617846024, 0.999489157365, 6.732862933377, -0.012220869129, -0.005617846024), ('candidates', 4, 0.005571030641, 7.487840033823, (4, 0, 24, 0.003039513678), 0.028914625114, 0.006184502296, 11.004184100418, 0.006969615739, 1.000633761917, 6.74377371374, -0.001310088766, 0.006969615739, 10.99299719888, -0.0042172858, 0.999616513272, 6.732862933377, -0.012220869129, -0.0042172858), ('check', 10, 0.013927576602, 6.165911938936, (10, 4, 56.0, 0.007092198582), 0.059524853427, 0.012731674411, 11.011157601116, 0.013943116436, 1.001267877102, 6.745788837085, 0.000705034578, 0.013943116436, 11.043785310734, 0.046570826055, 1.004234783828, 6.733029712319, -0.012054090187, 0.046570826055), ('checks', 43, 0.059888579387, 4.061575279121, (42, 25, 161.316666666667, 0.020430175616), 0.168602488154, 0.03606211289, 10.983263598326, -0.013950886353, 0.998731416363, 6.748804313737, 0.003720511231, -0.013950886353, 11.312592592593, 0.315378107913, 1.028677999174, 6.826936892481, 0.081853089975, 0.315378107913), ('colour', 7, 0.009749303621, 6.680485111765, (7, 3, 41.666666666667, 0.005276933468), 0.045144729721, 0.009655933062, 10.981868898187, -0.015345586493, 0.998604593326, 6.745024197634, -5.9604872e-05, -0.015345586493, 11.035161744023, 0.037947259343, 1.003450624646, 6.731585511038, -0.013498291468, 0.037947259343), ('counts', 10, 0.013927576602, 6.165911938936, (9, 6, 48.0, 0.006079027356), 0.059524853427, 0.012731674411, 11.012552301255, 0.015337816576, 1.001394700139, 6.745788837085, 0.000705034578, 0.015337816576, 11.049435028249, 0.052220543569, 1.004748524605, 6.733029712319, -0.012054090187, 0.052220543569), ('detail', 10, 0.013927576602, 6.165911938936, (10, 2, 58.0, 0.007345491388), 0.059524853427, 0.012731674411, 11.004184100418, 0.006969615739, 1.000633761917, 6.745788837085, 0.000705034578, 0.006969615739, 11.029661016949, 0.032446532269, 1.002950431886, 6.733029712319, -0.012054090187, 0.032446532269), ('diffuse', 4, 0.005571030641, 7.487840033823, (4, 1, 26.0, 0.003292806484), 0.028914625114, 0.006184502296, 10.980474198047, -0.016740286632, 0.998477770289, 6.74377371374, -0.001310088766, -0.016740286632, 11.0, 0.00278551532, 1.000253292806, 6.732862933377, -0.012220869129, 0.00278551532), ('exc', 4, 0.005571030641, 7.487840033823, (4, 0, 22, 0.002786220871), 0.028914625114, 0.006184502296, 10.998605299861, 0.001390815181, 1.000126469769, 6.74377371374, -0.001310088766, 0.001390815181, 10.991596638655, -0.005617846024, 0.999489157365, 6.732862933377, -0.012220869129, -0.005617846024), ('expected', 5, 0.006963788301, 7.165911938936, (5, 2, 29.833333333333, 0.003778284363), 0.03458935694, 0.007398261487, 10.998605299861, 0.001390815181, 1.000126469769, 6.74428212096, -0.000801681546, 0.001390815181, 11.023842917251, 0.026628432571, 1.00242137976, 6.732050926176, -0.01303287633, 0.026628432571), ('failed', 5, 0.006963788301, 7.165911938936, (5, 2, 25.75, 0.003261144883), 0.03458935694, 0.007398261487, 11.027894002789, 0.03067951811, 1.002789753546, 6.74428212096, -0.000801681546, 0.03067951811, 11.014025245442, 0.016810760762, 1.001528638073, 6.732050926176, -0.01303287633, 0.016810760762), ('found', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.001394700139, 0.00418021546, 1.000380115843, 6.74308999687, -0.001993805636, 0.00418021546, 10.981818181818, -0.015396302861, 0.998599981579, 6.734185324556, -0.01089847795, -0.015396302861), ('g', 6, 0.008356545961, 6.902877533102, (5, 5, 21.5, 0.00272289767), 0.039983649859, 0.008552038056, 10.963737796374, -0.033476688306, 0.996955893845, 6.744687273059, -0.000396529447, -0.033476688306, 10.980337078652, -0.016877406028, 0.998465301731, 6.731647477201, -0.013436325305, -0.016877406028), ('get', 4, 0.005571030641, 7.487840033823, (4, 2, 26.0, 0.003292806484), 0.028914625114, 0.006184502296, 11.002789400279, 0.005574915599, 1.00050693888, 6.74377371374, -0.001310088766, 0.005574915599, 10.978991596639, -0.018222888041, 0.998342954203, 6.732862933377, -0.012220869129, -0.018222888041), ('group', 13, 0.018105849582, 5.787400315682, (12, 5, 61.9, 0.007839412361), 0.072631981547, 0.015535136798, 11.006973500697, 0.009759016018, 1.000887407991, 6.746341431773, 0.001257629266, 0.009759016018, 11.060992907801, 0.063778423122, 1.005799507067, 6.736382627783, -0.008701174723, 0.063778423122), ('help', 5, 0.006963788301, 7.165911938936, (2, 4, 11.384615384615, 0.001441820591), 0.03458935694, 0.007398261487, 11.008368200837, 0.011153716157, 1.001014231028, 6.74428212096, -0.000801681546, 0.011153716157, 11.035063113604, 0.037848628925, 1.003441655974, 6.732050926176, -0.01303287633, 0.037848628925), ('hint', 5, 0.006963788301, 7.165911938936, (5, 1, 31.0, 0.003926038501), 0.03458935694, 0.007398261487, 11.002789400279, 0.005574915599, 1.00050693888, 6.74428212096, -0.000801681546, 0.005574915599, 11.007012622721, 0.009798138041, 1.00089096544, 6.732050926176, -0.01303287633, 0.009798138041), ('is_file', 10, 0.013927576602, 6.165911938936, (10, 5, 53.9, 0.006826241135), 0.059524853427, 0.012731674411, 11.008368200837, 0.011153716157, 1.001014231028, 6.745788837085, 0.000705034578, 0.011153716157, 11.053672316384, 0.056457831705, 1.005133830188, 6.733029712319, -0.012054090187, 0.056457831705), ('join', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 10.993026499303, -0.004187985377, 0.999619177621, 6.74308999687, -0.001993805636, -0.004187985377, 11.005594405594, 0.008379920915, 1.000762003953, 6.734185324556, -0.01089847795, 0.008379920915), ('len', 4, 0.005571030641, 7.487840033823, (4, 2, 22.833333333333, 0.002891759541), 0.028914625114, 0.006184502296, 11.001394700139, 0.00418021546, 1.000380115843, 6.74377371374, -0.001310088766, 0.00418021546, 11.019607843137, 0.022393358458, 1.002036275503, 6.732862933377, -0.012220869129, 0.022393358458), ('line', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 10.979079497908, -0.018134986772, 0.998350947252, 6.74308999687, -0.001993805636, -0.018134986772, 10.969230769231, -0.027983715449, 0.997455381498, 6.734185324556, -0.01089847795, -0.027983715449), ('lines', 6, 0.008356545961, 6.902877533102, (6, 2, 36.0, 0.004559270517), 0.039983649859, 0.008552038056, 11.02649930265, 0.02928481797, 1.002662930509, 6.744687273059, -0.000396529447, 0.02928481797, 11.011235955056, 0.014021470377, 1.001275001992, 6.731647477201, -0.013436325305, 0.014021470377), ('link', 7, 0.009749303621, 6.680485111765, (7, 3, 41.666666666667, 0.005276933468), 0.045144729721, 0.009655933062, 10.995815899582, -0.001398585098, 0.999872823695, 6.745024197634, -5.9604872e-05, -0.001398585098, 11.042194092827, 0.044979608147, 1.004090091014, 6.731585511038, -0.013498291468, 0.044979608147), ('list', 12, 0.016713091922, 5.902877533102, (12, 7, 53.75, 0.006807244174), 0.068382667174, 0.014626257835, 11.004184100418, 0.006969615739, 1.000633761917, 6.746173559913, 0.001089757407, 0.006969615739, 11.103399433428, 0.106184948748, 1.009655622239, 6.735083262681, -0.010000539825, 0.106184948748), ('m', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.005578800558, 0.008364315878, 1.000760584954, 6.74308999687, -0.001993805636, 0.008364315878, 11.015384615385, 0.018170130705, 1.001652248461, 6.734185324556, -0.01089847795, 0.018170130705), ('matched', 6, 0.008356545961, 6.902877533102, (6, 2, 34.833333333333, 0.00441151638), 0.039983649859, 0.008552038056, 11.0, 0.00278551532, 1.000253292806, 6.744687273059, -0.000396529447, 0.00278551532, 10.974719101124, -0.022495383556, 0.997954447139, 6.731647477201, -0.013436325305, -0.022495383556), ('minimum', 3, 0.004178272981, 7.902877533102, (3, 1, 20.5, 0.002596251266), 0.022887983066, 0.004895473597, 10.994421199442, -0.002793285238, 0.999746000658, 6.74308999687, -0.001993805636, -0.002793285238, 11.034965034965, 0.037750550285, 1.003432737475, 6.734185324556, -0.01089847795, 0.037750550285), ('missing', 4, 0.005571030641, 7.487840033823, (4, 0, 28, 0.003546099291), 0.028914625114, 0.006184502296, 10.997210599721, -3.884959e-06, 0.999999646732, 6.74377371374, -0.001310088766, -3.884959e-06, 11.014005602241, 0.016791117561, 1.001526851876, 6.732862933377, -0.012220869129, 0.016791117561), ('model', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 10.980474198047, -0.016740286632, 0.998477770289, 6.74308999687, -0.001993805636, -0.016740286632, 10.979020979021, -0.018193505659, 0.998345626005, 6.734185324556, -0.01089847795, -0.018193505659), ('name', 12, 0.016713091922, 5.902877533102, (12, 3, 65.416666666667, 0.008284785545), 0.068382667174, 0.014626257835, 11.004184100418, 0.006969615739, 1.000633761917, 6.746173559913, 0.001089757407, 0.006969615739, 10.961756373938, -0.035458110742, 0.996775718907, 6.735083262681, -0.010000539825, -0.035458110742), ('ok', 5, 0.006963788301, 7.165911938936, (5, 0, 33, 0.004179331307), 0.03458935694, 0.007398261487, 11.008368200837, 0.011153716157, 1.001014231028, 6.74428212096, -0.000801681546, 0.011153716157, 11.002805049088, 0.005590564409, 1.00050836186, 6.732050926176, -0.01303287633, 0.005590564409), ('os', 3, 0.004178272981, 7.902877533102, (3, 0, 22, 0.002786220871), 0.022887983066, 0.004895473597, 10.979079497908, -0.018134986772, 0.998350947252, 6.74308999687, -0.001993805636, -0.018134986772, 10.981818181818, -0.015396302861, 0.998599981579, 6.734185324556, -0.01089847795, -0.015396302861), ('p', 4, 0.005571030641, 7.487840033823, (4, 1, 26.0, 0.003292806484), 0.028914625114, 0.006184502296, 11.029288702929, 0.032074218249, 1.002916576583, 6.74377371374, -0.001310088766, 0.032074218249, 11.018207282913, 0.020992798234, 1.001908919596, 6.732862933377, -0.012220869129, 0.020992798234), ('parser', 7, 0.009749303621, 6.680485111765, (5, 4, 29.038461538462, 0.00367761671), 0.045144729721, 0.009655933062, 10.998605299861, 0.001390815181, 1.000126469769, 6.745024197634, -5.9604872e-05, 0.001390815181, 11.039381153305, 0.042166668626, 1.003834304467, 6.731585511038, -0.013498291468, 0.042166668626), ('path', 10, 0.013927576602, 6.165911938936, (9, 5, 48.45, 0.006136018237), 0.059524853427, 0.012731674411, 11.019525801953, 0.022311317273, 1.002028815324, 6.745788837085, 0.000705034578, 0.022311317273, 11.074858757062, 0.077644272382, 1.007060358102, 6.733029712319, -0.012054090187, 0.077644272382), ('plugin', 4, 0.005571030641, 7.487840033823, (4, 1, 22.833333333333, 0.002891759541), 0.028914625114, 0.006184502296, 11.002789400279, 0.005574915599, 1.00050693888, 6.74377371374, -0.001310088766, 0.005574915599, 10.980392156863, -0.016822327817, 0.99847031011, 6.732862933377, -0.012220869129, -0.016822327817), ('print', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.0, 0.00278551532, 1.000253292806, 6.74308999687, -0.001993805636, 0.00278551532, 10.98041958042, -0.01679490426, 0.998472803792, 6.734185324556, -0.01089847795, -0.01679490426), ('proc', 8, 0.011142061281, 6.487840033823, (8, 4, 45.5, 0.005762411348), 0.050106161865, 0.01071712574, 10.995815899582, -0.001398585098, 0.999872823695, 6.745312630125, 0.000228827618, -0.001398585098, 11.050704225352, 0.053489740672, 1.004863935385, 6.731817504412, -0.013266298094, 0.053489740672), ('r', 7, 0.009749303621, 6.680485111765, (6, 5, 29.5, 0.003736068896), 0.045144729721, 0.009655933062, 10.987447698745, -0.009766785935, 0.999111885473, 6.745024197634, -5.9604872e-05, -0.009766785935, 11.005625879044, 0.008411394364, 1.000764865901, 6.731585511038, -0.013498291468, 0.008411394364), ('readme', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.001394700139, 0.00418021546, 1.000380115843, 6.74308999687, -0.001993805636, 0.00418021546, 11.011188811189, 0.013974326509, 1.001270715101, 6.734185324556, -0.01089847795, 0.013974326509), ('rel', 9, 0.012534818942, 6.317915032381, (9, 4, 41.35, 0.005236828774), 0.054893043072, 0.011740984002, 11.001394700139, 0.00418021546, 1.000380115843, 6.745564805114, 0.000481002608, 0.00418021546, 11.043723554302, 0.046509069622, 1.004229168185, 6.732308038576, -0.01277576393, 0.046509069622), ('returncode', 4, 0.005571030641, 7.487840033823, (4, 3, 21.5, 0.00272289767), 0.028914625114, 0.006184502296, 11.011157601116, 0.013943116436, 1.001267877102, 6.74377371374, -0.001310088766, 0.013943116436, 11.021008403361, 0.023793918682, 1.00216363141, 6.732862933377, -0.012220869129, 0.023793918682), ('rgb', 8, 0.011142061281, 6.487840033823, (7, 2, 47.0, 0.005952380952), 0.050106161865, 0.01071712574, 11.004184100418, 0.006969615739, 1.000633761917, 6.745312630125, 0.000228827618, 0.006969615739, 10.943661971831, -0.053552512849, 0.995130356608, 6.731817504412, -0.013266298094, -0.053552512849), ('root', 23, 0.032033426184, 4.964278077766, (23, 5, 93.4, 0.011828774063), 0.110226229975, 0.023576109655, 11.006973500697, 0.009759016018, 1.000887407991, 6.74752450437, 0.002440701863, 0.009759016018, 11.132374100719, 0.13515961604, 1.012290350091, 6.757046075386, 0.01196227288, 0.13515961604), ('run', 4, 0.005571030641, 7.487840033823, (4, 1, 25.0, 0.003166160081), 0.028914625114, 0.006184502296, 10.998605299861, 0.001390815181, 1.000126469769, 6.74377371374, -0.001310088766, 0.001390815181, 11.015406162465, 0.018191677785, 1.001654207782, 6.732862933377, -0.012220869129, 0.018191677785), ('s', 6, 0.008356545961, 6.902877533102, (4, 3, 23.25, 0.002944528875), 0.039983649859, 0.008552038056, 11.020920502092, 0.023706017412, 1.002155638361, 6.744687273059, -0.000396529447, 0.023706017412, 11.023876404494, 0.026661919815, 1.002424424826, 6.731647477201, -0.013436325305, 0.026661919815), ('shutil', 3, 0.004178272981, 7.902877533102, (3, 2, 19.0, 0.002406281662), 0.022887983066, 0.004895473597, 11.011157601116, 0.013943116436, 1.001267877102, 6.74308999687, -0.001993805636, 0.013943116436, 11.0, 0.00278551532, 1.000253292806, 6.734185324556, -0.01089847795, 0.00278551532), ('spec', 4, 0.005571030641, 7.487840033823, (4, 0, 28, 0.003546099291), 0.028914625114, 0.006184502296, 11.001394700139, 0.00418021546, 1.000380115843, 6.74377371374, -0.001310088766, 0.00418021546, 10.988795518207, -0.008418966472, 0.999234445551, 6.732862933377, -0.012220869129, -0.008418966472), ('st_size', 3, 0.004178272981, 7.902877533102, (3, 2, 15.333333333333, 0.001941911516), 0.022887983066, 0.004895473597, 11.005578800558, 0.008364315878, 1.000760584954, 6.74308999687, -0.001993805636, 0.008364315878, 11.002797202797, 0.005582718118, 1.00050764838, 6.734185324556, -0.01089847795, 0.005582718118), ('stat', 3, 0.004178272981, 7.902877533102, (3, 2, 15.333333333333, 0.001941911516), 0.022887983066, 0.004895473597, 11.005578800558, 0.008364315878, 1.000760584954, 6.74308999687, -0.001993805636, 0.008364315878, 11.002797202797, 0.005582718118, 1.00050764838, 6.734185324556, -0.01089847795, 0.005582718118), ('status', 5, 0.006963788301, 7.165911938936, (5, 2, 26.75, 0.003387791287), 0.03458935694, 0.007398261487, 11.002789400279, 0.005574915599, 1.00050693888, 6.74428212096, -0.000801681546, 0.005574915599, 10.981767180926, -0.015447303754, 0.99859534396, 6.732050926176, -0.01303287633, -0.015447303754), ('str', 21, 0.029247910864, 5.095522611044, (18, 5, 91.5, 0.011588145897), 0.103302074872, 0.022095113344, 11.005578800558, 0.008364315878, 1.000760584954, 6.747337160717, 0.002253358211, 0.008364315878, 11.140602582496, 0.143388097817, 1.013038583363, 6.751958449588, 0.006874647082, 0.143388097817), ('strict', 4, 0.005571030641, 7.487840033823, (4, 2, 16.25, 0.002058004053), 0.028914625114, 0.006184502296, 11.029288702929, 0.032074218249, 1.002916576583, 6.74377371374, -0.001310088766, 0.032074218249, 11.029411764706, 0.032197280026, 1.002927766851, 6.732862933377, -0.012220869129, 0.032197280026), ('subprocess', 4, 0.005571030641, 7.487840033823, (4, 2, 22.0, 0.002786220871), 0.028914625114, 0.006184502296, 11.018131101813, 0.020916617133, 1.001901992287, 6.74377371374, -0.001310088766, 0.020916617133, 10.991596638655, -0.005617846024, 0.999489157365, 6.732862933377, -0.012220869129, -0.005617846024), ('tail', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.029288702929, 0.032074218249, 1.002916576583, 6.74308999687, -0.001993805636, 0.032074218249, 10.988811188811, -0.008403295868, 0.999235870512, 6.734185324556, -0.01089847795, -0.008403295868), ('text', 5, 0.006963788301, 7.165911938936, (5, 1, 33.0, 0.004179331307), 0.03458935694, 0.007398261487, 10.979079497908, -0.018134986772, 0.998350947252, 6.74428212096, -0.000801681546, -0.018134986772, 11.009817671809, 0.01260318713, 1.001146034493, 6.732050926176, -0.01303287633, 0.01260318713), ('tool', 4, 0.005571030641, 7.487840033823, (4, 1, 24.4, 0.003090172239), 0.028914625114, 0.006184502296, 11.006973500697, 0.009759016018, 1.000887407991, 6.74377371374, -0.001310088766, 0.009759016018, 11.005602240896, 0.008387756217, 1.000762716434, 6.732862933377, -0.012220869129, 0.008387756217), ('tuple', 3, 0.004178272981, 7.902877533102, (3, 2, 12.75, 0.001614741641), 0.022887983066, 0.004895473597, 11.027894002789, 0.03067951811, 1.002789753546, 6.74308999687, -0.001993805636, 0.03067951811, 11.025174825175, 0.027960340495, 1.002542492968, 6.734185324556, -0.01089847795, 0.027960340495), ('validator', 3, 0.004178272981, 7.902877533102, (3, 0, 22, 0.002786220871), 0.022887983066, 0.004895473597, 10.981868898187, -0.015345586493, 0.998604593326, 6.74308999687, -0.001993805636, -0.015345586493, 10.969230769231, -0.027983715449, 0.997455381498, 6.734185324556, -0.01089847795, -0.027983715449), ('visual', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 10.980474198047, -0.016740286632, 0.998477770289, 6.74308999687, -0.001993805636, -0.016740286632, 10.986013986014, -0.011200498666, 0.998981514939, 6.734185324556, -0.01089847795, -0.011200498666), ('visuals', 3, 0.004178272981, 7.902877533102, (3, 0, 22, 0.002786220871), 0.022887983066, 0.004895473597, 10.998605299861, 0.001390815181, 1.000126469769, 6.74308999687, -0.001993805636, 0.001390815181, 11.033566433566, 0.036351948887, 1.003305559689, 6.734185324556, -0.01089847795, 0.036351948887), ('w', 3, 0.004178272981, 7.902877533102, (2, 2, 18.0, 0.002279635258), 0.022887983066, 0.004895473597, 11.006973500697, 0.009759016018, 1.000887407991, 6.74308999687, -0.001993805636, 0.009759016018, 11.043356643357, 0.046142158677, 1.004195804196, 6.734185324556, -0.01089847795, 0.046142158677), ('which', 3, 0.004178272981, 7.902877533102, (3, 2, 19.0, 0.002406281662), 0.022887983066, 0.004895473597, 11.011157601116, 0.013943116436, 1.001267877102, 6.74308999687, -0.001993805636, 0.013943116436, 11.0, 0.00278551532, 1.000253292806, 6.734185324556, -0.01089847795, 0.00278551532), ('world', 8, 0.011142061281, 6.487840033823, (8, 1, 47.5, 0.006015704154), 0.050106161865, 0.01071712574, 10.979079497908, -0.018134986772, 0.998350947252, 6.745312630125, 0.000228827618, -0.018134986772, 11.032394366197, 0.035179881518, 1.003198981121, 6.731817504412, -0.013266298094, 0.035179881518), ('wrong', 3, 0.004178272981, 7.902877533102, (3, 0, 21, 0.002659574468), 0.022887983066, 0.004895473597, 11.005578800558, 0.008364315878, 1.000760584954, 6.74308999687, -0.001993805636, 0.008364315878, 11.016783216783, 0.019568732104, 1.001779426248, 6.734185324556, -0.01089847795, 0.019568732104)], (83, (0.027738155402, 0.016791117561, -0.053552512849, 0.351690624809), (0.00522203966, 0.005574915599, -0.034871388445, 0.054389420481)), ((0, 20, 6, 12, 38, 7), ([], ['Optional', 'allow_unbuilt', 'arg', 'argv', 'attrib', 'base', 'found', 'g', 'get', 'line', 'matched', 'model', 'name', 'os', 'plugin', 'print', 'rgb', 'status', 'validator', 'visual'], ['cand', 'candidates', 'exc', 'spec', 'subprocess', 'tail'], ['args', 'b', 'diffuse', 'hint', 'join', 'ok', 'r', 'shutil', 'st_size', 'stat', 'tool', 'which'], ['PASS', 'Path', 'WARN', 'action', 'add_argument', 'bool', 'c', 'check', 'colour', 'counts', 'detail', 'expected', 'failed', 'group', 'help', 'is_file', 'len', 'lines', 'link', 'm', 'minimum', 'missing', 'p', 'parser', 'path', 'proc', 'readme', 'rel', 'returncode', 'run', 's', 'strict', 'text', 'tuple', 'visuals', 'w', 'world', 'wrong'], ['Check', 'FAIL', 'append', 'checks', 'list', 'root', 'str']), [('checks', 43, 4.061575279121, 161.316666666667, 0.315378107913, -0.013950886353), ('Check', 33, 4.443445914465, 125.866666666667, 0.351690624809, 0.011153716157), ('root', 23, 4.964278077766, 93.4, 0.13515961604, 0.009759016018), ('append', 22, 5.028408415186, 83.033333333333, 0.175199308424, 0.011153716157), ('str', 21, 5.095522611044, 91.5, 0.143388097817, 0.008364315878), ('FAIL', 19, 5.239912520379, 80.933333333333, 0.155861337924, 0.008364315878), ('WARN', 14, 5.680485111765, 67.2, 0.043978697139, 0.008364315878), ('PASS', 13, 5.787400315682, 61.75, 0.075125940852, 0.008364315878), ('group', 13, 5.787400315682, 61.9, 0.063778423122, 0.009759016018), ('Path', 12, 5.902877533102, 66.5, 0.069357753281, 0.00418021546)], [('Optional', 3, 7.902877533102, 21, -0.01679490426, 0.00418021546), ('arg', 3, 7.902877533102, 20.0, -0.034976722442, 0.001390815181), ('argv', 3, 7.902877533102, 21, -0.013997701463, 0.00278551532), ('attrib', 3, 7.902877533102, 18.0, -0.022389309854, -0.012556186214), ('base', 3, 7.902877533102, 21, -0.034976722442, 0.005574915599), ('found', 3, 7.902877533102, 21, -0.015396302861, 0.00418021546), ('join', 3, 7.902877533102, 21, 0.008379920915, -0.004187985377), ('line', 3, 7.902877533102, 21, -0.027983715449, -0.018134986772), ('m', 3, 7.902877533102, 21, 0.018170130705, 0.008364315878), ('minimum', 3, 7.902877533102, 20.5, 0.037750550285, -0.002793285238)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-brotli inventory")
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
