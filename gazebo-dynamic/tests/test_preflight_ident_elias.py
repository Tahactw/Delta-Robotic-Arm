import ast,collections,math,os,unittest
# Distinct case-sensitively; Elias universal integer rank-coding profile.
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
 base=Belias0/N if N else 0.0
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
 dlen={v:len(delta_code(erank0[v])) for v in freq}
 lens_tok=[dlen[t] for t in x]
 ideal=lens_tok
 len_types=[dlen[v] for v in freq]
 wmean=sum(freq[v]*dlen[v] for v in freq)/N if N else 0.0
 wvar=sum(freq[v]*(dlen[v]-wmean)**2 for v in freq)/N if N else 0.0
 names5=("gamma","delta","omega","fib","unary")
 best5=min(names5,key=lambda nm:totals0[nm])
 gamma_unary=sum(freq[v]*(erank0[v].bit_length()-1) for v in freq)
 delta_unary=sum(freq[v]*((erank0[v].bit_length()-1).bit_length()-1) for v in freq)
 mean_rank=sum(freq[v]*erank0[v] for v in freq)/N if N else 0.0
 m_geo=max(1,round(math.log(2)/-math.log(mean_rank/(mean_rank+1)))) if mean_rank>0 else 1
 bands_r=[(1,1),(2,3),(4,7),(8,15),(16,31),(32,63),(64,127),(128,10**9)]
 band_rows=[]
 for lo,hi in bands_r:
  ids=[v for v in freq if lo<=erank0[v]<=hi]
  tk=sum(freq[v] for v in ids)
  db=sum(freq[v]*dlen[v] for v in ids)
  band_rows.append((lo,hi if hi<10**9 else -1,len(ids),
   r12(len(ids)/V) if V else 0.0,tk,r12(tk/N) if N else 0.0,db,
   r12(db/Belias0) if Belias0 else 0.0,
   r12(tk/len(ids)) if ids else 0.0))
 smallest={}
 for v in freq:
  l=dlen[v]
  if l not in smallest or erank0[v]<smallest[l]: smallest[l]=erank0[v]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Belias0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,
  totals0["gamma"],totals0["gamma"]/N if N else 0.0,
  totals0["omega"],totals0["omega"]/N if N else 0.0,
  totals0["fib"],totals0["fib"]/N if N else 0.0,
  totals0["unary"],totals0["unary"]/N if N else 0.0,
  names5.index(best5),mean_rank,m_geo,
  gamma_unary,gamma_unary/totals0["gamma"] if totals0["gamma"] else 0.0,
  delta_unary,delta_unary/Belias0 if Belias0 else 0.0,
  min(len_types) if len_types else 0,max(len_types) if len_types else 0,
  sum(len_types)/V if V else 0.0,med7(sorted(len_types)) if len_types else 0.0,
  math.sqrt(sum((l-sum(len_types)/V)**2 for l in len_types)/V) if V else 0.0,
  wmean,math.sqrt(wvar),
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N,
  Bdmc0/N if N else 0.0,len(states0),Brans0/N if N else 0.0,E0,
  Btans0/N if N else 0.0,Et0,Bgol0/N if N else 0.0,m_star0,
  Bpm0/N if N else 0.0))
 pair_rows=[tuple(r12(v) for v in (totals0[a]-totals0[b],
  totals0[a]/totals0[b] if totals0[b] else 0.0))
  for a in names5 for b in names5 if a!=b]
 totals=(Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
 comp_rows=[tuple(r12(v) for v in (Belias0-Tx,Belias0/Tx if Tx else 0.0,Tx-Belias0)) for Tx in totals]
 def sym_row(v):
  r=erank0[v]
  return (v,r,freq[v],r12(ps[v]),
   gamma_code(r),len(gamma_code(r)),delta_code(r),len(delta_code(r)),
   omega_code(r),len(omega_code(r)),fib_code(r),len(fib_code(r)),
   "0"*(r-1)+"1",r,freq[v]*dlen[v],
   r12(freq[v]*dlen[v]/Belias0) if Belias0 else 0.0)
 len_dist=[]
 for l in sorted(set(len_types)):
  tc=sum(1 for v in freq if dlen[v]==l)
  tk=sum(freq[v] for v in freq if dlen[v]==l)
  len_dist.append((l,tc,r12(tc/V) if V else 0.0,tk,r12(tk/N) if N else 0.0))
 # gamma/omega decode checks
 def decode_check(fn,kind):
  bits="".join(fn(erank0[t]) for t in x)
  inv={erank0[v]:v for v in freq}
  decoded=[]; pos=0
  while pos<len(bits):
   if kind=="gamma":
    z=0
    while pos<len(bits) and bits[pos]=="0": z+=1; pos+=1
    val=int(bits[pos:pos+z+1],2); pos+=z+1
   else:
    val=1
    while pos<len(bits) and bits[pos]=="1":
     # group length = val+1 bits total incl leading 1 already counted?
     grp=int(bits[pos:pos+val+1],2); pos+=val+1; val=grp
    pos+=1
   decoded.append(inv.get(val))
  return decoded==x and pos==len(bits)
 dist=(stats(lens_tok),len_dist,
  [sym_row(v) for v in sorted(freq,key=lambda v:(-freq[v],v))[:10]],
  [sym_row(v) for v in sorted(freq,key=lambda v:(freq[v],v))[:10]],
  band_rows,sorted(smallest.items()),pair_rows,edec_ok,
  decode_check(gamma_code,"gamma"),decode_check(omega_code,"omega"))
 cw_top=[(i+1,x[i],freq[x[i]],erank0[x[i]],delta_code(erank0[x[i]]),dlen[x[i]]) for i in range(min(10,N))]
 cw_bot=[(i+1,x[i],freq[x[i]],erank0[x[i]],delta_code(erank0[x[i]]),dlen[x[i]]) for i in range(max(0,N-10),N)]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  cum=sum(lens_tok[:k])
  row=[k,cum,cum/k if k else 0.0]
  row+=[cum/k-prev,(cum/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cum/k
 merges=pref
 def var_row(seq,**kw):
  out=elias(seq,**kw)
  tt,ok2=out[0],out[3]
  n=len(seq)
  return tuple(r12(v) for v in (tt["delta"]/n if n else 0.0,
   tt["gamma"]/n if n else 0.0,tt["omega"]/n if n else 0.0,
   (tt["delta"]/n-base) if n else 0.0,
   (tt["delta"]/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,order="asc"),var_row(x,order="fasc"),
  var_row(x,shift=2),var_row(x,order="first"),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Belias0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Belias0/(2*N) if N else 0.0))]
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
  out=elias(seq2); B2=out[0]["delta"]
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
 ent_comps=[(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   r12(ib/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib/sum(ideal) if ideal else 0.0)),r12(ib/(k*obs)) if obs else 0.0,r12(sum(erank0[v] for v in ids_k)/len(ids_k)) if ids_k else 0.0,r12(sum(lens_tok[i] for i in range(N) if x[i] in ids_k)/(k*obs)) if obs else 0.0))
  _cum_cov[0]+=ib/sum(ideal) if ideal else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(ideal[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib_g/sum(ideal) if ideal else 0.0)),r12(ib_g/gttok) if gttok else 0.0,r12(sum(erank0[v] for v in ids_g)/len(ids_g)) if ids_g else 0.0,r12(sum(lens_tok[i] for i in range(N) if x[i] in ids_g)/gttok) if gttok else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   out=elias(seq2); B2=out[0]["delta"]
   return Hb2,B2/N2 if N2 else 0.0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(erank0[v],delta_code(erank0[v]),dlen[v],f*dlen[v],r12(f*dlen[v]/Belias0) if Belias0 else 0.0),r12(term),r12(term/H) if H else 0.0,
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 6126, 8.532033426184, 1.786949623678, 1.264926230125, 0.790559936369, 6458, 8.994428969359, 6854, 9.545961002786, 5490, 7.646239554318, 31727, 44.188022284123, 3, 44.188022284123, 31, 2870, 0.444410034066, 1027, 0.167646098596, 1, 14, 11.011560693642, 11.0, 2.311040201466, 8.532033426184, 3.18919730193, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605, 6.770194986072, 4849, 6.898328690808, 28, 6.782729805014), [(1256, 1.257905544148, -1256), (1173, 1.23682616596, -1173), (1256.0, 1.257905544148, -1256.0), (930, 1.178983833718, -930), (382, 1.066504178273, -382), (382, 1.066504178273, -382), (1283.029829800603, 1.264926230125, -1283.029829800603), (1281.029829800603, 1.26440406954, -1281.029829800603), (1265, 1.260234519646, -1265), (1254, 1.257389162562, -1254), (-475.417244099215, 0.927982548819, 475.417244099215), (474, 1.083864118896, -474), (1207.755493535626, 1.245566378806, -1207.755493535626), (1269.230876850457, 1.26133234763, -1269.230876850457), (1649.442640524726, 1.368462304416, -1649.442640524726), (-138, 0.977969348659, 138)], ((8.532033426184, 9.0, 3.18919730193, 1, 14), [(1, 1, 0.005780346821, 43, 0.059888579387), (4, 2, 0.011560693642, 56, 0.077994428969), (5, 4, 0.023121387283, 76, 0.105849582173), (8, 8, 0.046242774566, 92, 0.128133704735), (9, 16, 0.092485549133, 119, 0.16573816156), (10, 32, 0.184971098266, 133, 0.185236768802), (11, 64, 0.369942196532, 148, 0.206128133705), (14, 46, 0.265895953757, 51, 0.071030640669)], [('checks', 1, 43, 0.059888579387, '1', 1, '1', 1, '0', 1, '11', 2, '1', 1, 43, 0.007019262161), ('Check', 2, 33, 0.045961002786, '010', 3, '0100', 4, '100', 3, '011', 3, '01', 2, 132, 0.021547502449), ('root', 3, 23, 0.032033426184, '011', 3, '0101', 4, '110', 3, '0011', 4, '001', 3, 92, 0.015017956252), ('append', 4, 22, 0.030640668524, '00100', 5, '01100', 5, '101000', 6, '1011', 4, '0001', 4, 110, 0.01795625204), ('str', 5, 21, 0.029247910864, '00101', 5, '01101', 5, '101010', 6, '00011', 5, '00001', 5, 105, 0.017140058766), ('FAIL', 6, 19, 0.026462395543, '00110', 5, '01110', 5, '101100', 6, '10011', 5, '000001', 6, 95, 0.015507672217), ('WARN', 7, 14, 0.019498607242, '00111', 5, '01111', 5, '101110', 6, '01011', 5, '0000001', 7, 70, 0.011426705844), ('PASS', 8, 13, 0.018105849582, '0001000', 7, '00100000', 8, '1110000', 7, '000011', 6, '00000001', 8, 104, 0.016976820111), ('group', 9, 13, 0.018105849582, '0001001', 7, '00100001', 8, '1110010', 7, '100011', 6, '000000001', 9, 104, 0.016976820111), ('Path', 10, 12, 0.016713091922, '0001010', 7, '00100010', 8, '1110100', 7, '010011', 6, '0000000001', 10, 96, 0.015670910872)], [('ImportError', 133, 1, 0.00139275766, '000000010000101', 15, '00010000000101', 14, '10111100001010', 14, '01001001011', 11, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 133, 14, 0.002285341169), ('Iterable', 134, 1, 0.00139275766, '000000010000110', 15, '00010000000110', 14, '10111100001100', 14, '00101001011', 11, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 134, 14, 0.002285341169), ('ModuleNotFoundError', 135, 1, 0.00139275766, '000000010000111', 15, '00010000000111', 14, '10111100001110', 14, '10101001011', 11, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 135, 14, 0.002285341169), ('ParseError', 136, 1, 0.00139275766, '000000010001000', 15, '00010000001000', 14, '10111100010000', 14, '00000101011', 11, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 136, 14, 0.002285341169), ('SystemExit', 137, 1, 0.00139275766, '000000010001001', 15, '00010000001001', 14, '10111100010010', 14, '10000101011', 11, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 137, 14, 0.002285341169), ('X_OK', 138, 1, 0.00139275766, '000000010001010', 15, '00010000001010', 14, '10111100010100', 14, '01000101011', 11, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 138, 14, 0.002285341169), ('__class__', 139, 1, 0.00139275766, '000000010001011', 15, '00010000001011', 14, '10111100010110', 14, '00100101011', 11, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 139, 14, 0.002285341169), ('__file__', 140, 1, 0.00139275766, '000000010001100', 15, '00010000001100', 14, '10111100011000', 14, '10100101011', 11, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 140, 14, 0.002285341169), ('access', 141, 1, 0.00139275766, '000000010001101', 15, '00010000001101', 14, '10111100011010', 14, '00010101011', 11, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 141, 14, 0.002285341169), ('allow_unbuilt_plugin', 142, 1, 0.00139275766, '000000010001110', 15, '00010000001110', 14, '10111100011100', 14, '10010101011', 11, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 142, 14, 0.002285341169)], [(1, 1, 1, 0.005780346821, 43, 0.059888579387, 43, 0.007019262161, 43.0), (2, 3, 2, 0.011560693642, 56, 0.077994428969, 224, 0.036565458701, 28.0), (4, 7, 4, 0.023121387283, 76, 0.105849582173, 380, 0.062030688867, 19.0), (8, 15, 8, 0.046242774566, 92, 0.128133704735, 736, 0.120143650016, 11.5), (16, 31, 16, 0.092485549133, 119, 0.16573816156, 1071, 0.174828599412, 7.4375), (32, 63, 32, 0.184971098266, 133, 0.185236768802, 1330, 0.217107411035, 4.15625), (64, 127, 64, 0.369942196532, 148, 0.206128133705, 1628, 0.265752530199, 2.3125), (128, -1, 46, 0.265895953757, 51, 0.071030640669, 714, 0.116552399608, 1.108695652174)], [(1, 1), (4, 2), (5, 4), (8, 8), (9, 16), (10, 32), (11, 64), (14, 128)], [(332, 1.054195233431), (-396, 0.942223519113), (968, 1.176320582878), (-25269, 0.203549027642), (-332, 0.948590895014), (-728, 0.893784651299), (636, 1.115846994536), (-25601, 0.19308475431), (396, 1.061319293899), (728, 1.118837740777), (1364, 1.248451730419), (-24873, 0.216030510291), (-968, 0.850108392691), (-636, 0.896180215475), (-1364, 0.800992121389), (-26237, 0.173038736723), (25269, 4.912821306906), (25601, 5.17907280444), (24873, 4.628975780566), (26237, 5.779052823315)], True, True, True), [(1, 'PASS', 13, 8, '00100000', 8), (2, 'WARN', 14, 7, '01111', 5), (3, 'FAIL', 19, 6, '01110', 5), (4, 'REQUIRED_FILES', 2, 90, '00111011010', 11), (5, 'REQUIRED_MODULES', 2, 91, '00111011011', 11), (6, 'TOOLS', 2, 93, '00111011101', 11), (7, 'COLOUR_GROUPS', 2, 85, '00111010101', 11), (8, 'COLOUR_MIN_COUNT', 2, 86, '00111010110', 11), (9, 'dataclass', 1, 145, '00010000010001', 14), (10, 'Check', 33, 2, '0100', 4)], [(709, 'print', 3, 71, '00111000111', 11), (710, 'render_text', 2, 120, '00111111000', 11), (711, 'root', 23, 3, '0101', 4), (712, 'checks', 43, 1, '1', 1), (713, 'strict', 4, 56, '0011011000', 10), (714, 'args', 7, 22, '001010110', 9), (715, 'failed', 5, 35, '0011000011', 10), (716, '__name__', 2, 96, '00111100000', 11), (717, 'SystemExit', 1, 137, '00010000001001', 14), (718, 'main', 2, 115, '00111110011', 11)], (), (), [(1, 8, 8.0, 0.0, 0.0), (2, 13, 6.5, -1.5, 0.8125), (4, 29, 7.25, 0.75, 1.115384615385), (8, 73, 9.125, 1.875, 1.258620689655), (16, 132, 8.25, -0.875, 0.904109589041), (32, 271, 8.46875, 0.21875, 1.026515151515), (64, 568, 8.875, 0.40625, 1.047970479705), (128, 1103, 8.6171875, -0.2578125, 0.970950704225), (256, 2121, 8.28515625, -0.33203125, 0.961468721668), (718, 6126, 8.532033426184, 0.246877176184, 1.029797528101)], [(10.697771587744, 11.760445682451, 11.959610027855, 2.16573816156, 1.25383610839, 1), (12.685236768802, 13.874651810585, 13.364902506964, 4.153203342618, 1.486777668952, 1), (8.83704735376, 9.275766016713, 9.852367688022, 0.305013927577, 1.035749265426, 1), (10.16991643454, 10.91643454039, 11.181058495822, 1.637883008357, 1.191968658178, 1), (8.532033426184, 8.994428969359, 9.545961002786, 0.0, 1.0, 1), (8.08635097493, 8.470752089136, 9.104456824513, -0.445682451253, 0.947763630428, 1), (8.200886262925, 8.630723781388, 9.276218611521, -0.331147163259, 0.961187779429, 1), (8.08635097493, 8.470752089136, 9.104456824513, -0.445682451253, 0.947763630428, 1), (5.118384401114, 5.610027855153, 5.725626740947, -3.41364902507, 0.599902056807, 1), (7.149025069638, 7.754874651811, 8.118384401114, -1.383008356546, 0.837904015671, 1), (8.196378830084, 8.735376044568, 9.24930362117, -0.3356545961, 0.960659484166, 1)], 0.6107434329284556, [], [(8.539638386648, 0.007604960464, 1.000891342085), (8.524407252441, -0.007626173743, 0.999106171605)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.701430040845, 4.781557082609, 19.408121055678, 4.692741566437, 3361.070678535174, 4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.037646002508, 1.005581250524, -1.74930362117, 0.794972249429, 0.647800638229), (0.153244888302, 1.022719493603, -1.633704735376, 0.808521057786, 2.636990114066), (21.254916197494, 4.151171552472, 19.467966573816, 3.281749918381, 365.74795093823), (0.025111183566, 1.003722886817, -1.761838440111, 0.793503101534, 0.432105393861), (4842.254916197494, 718.893959211947, 4840.467966573816, 568.328762650996, 83324.00829360238), (0.040431517828, 1.005994220237, -1.74651810585, 0.795298726738, 0.695732914755), (598.254916197494, 89.69495675876, 596.467966573816, 70.909239307868, 10294.583507403117), (2.449090632172, 1.363092691489, 0.662141008495, 1.077606471449, 42.143185701419), (24.254916197494, 4.595939933093, 22.467966573816, 3.633365981064, 417.371012756938), (1.126782492759, 1.167052408206, -0.660167130919, 0.922624877571, 19.38932075997), (-5.870431991921, 0.129672489801, -7.657381615599, 0.102513875286, -101.016557873823), (0.104838908447, 1.015543010512, -1.682110715231, 0.802847617771, 1.804035150589), (0.019218597424, 1.002849274818, -1.767731026254, 0.792812458888, 0.330707614289), (-4.94424814791, 0.266984919287, -6.731197771588, 0.211067580803, -85.079075928864), (-0.510324248919, 0.924341303405, -2.297273872597, 0.730747202004, -8.781500083184), (-5.945361966623, 0.118563661965, -7.732311590301, 0.093731681058, -102.305929445858), (1.979150180781, 1.293421140305, 0.192200557103, 1.022526934378, 34.056597376985), (-1.472593310173, 0.781679019373, -3.25954293385, 0.617964115817, -25.339925161621), (0.037646002508, 1.005581250524, -1.74930362117, 0.794972249429, 0.647800638229), (-6.707437799998, 0.005581250524, -8.494387423676, 0.004412313059, -115.419492064818), (0.491684999722, 1.072895313701, -1.295264623955, 0.84818805093, 8.460761711998), (1.254916197494, 1.186049014992, -0.532033426184, 0.937642833823, 21.594205480175), (0.0, 1.0, -1.786949623678, 0.790559936369, 0.0), (0.00278551532, 1.000412969713, -1.784164108357, 0.790886413679, 0.047932276526), (0.435776669888, 1.06460656126, -1.35117295379, 0.841635295328, 7.498708656262), (-0.424755749412, 0.937027357725, -2.21170537309, 0.740776288299, -7.30906410325), (0.117028987895, 1.017350264477, -1.669920635782, 0.804276360351, 2.013798225568), (-0.149010983907, 0.977908208664, -1.935960607585, 0.773095051217, -2.564134411302), (0.152263316386, 1.022573969552, -1.634686307292, 0.808406012302, 2.620099531505), (0.121880812774, 1.018069577242, -1.665068810904, 0.804845020204, 2.097286910775), (0.0, 1.0, -1.786949623678, 0.790559936369, 0.0), (0.118854667432, 1.017620932654, -1.668094956246, 0.804490339767, 2.045213948088), (-0.288570643003, 0.957217634139, -2.075520266681, 0.756737911937, -4.965633380939), (0.228275469108, 1.03384323691, -1.55867415457, 0.817315043588, 3.928092884478), (-0.15750412887, 0.976649047887, -1.944453752548, 0.772099609153, -2.71028179379), (0.092653593457, 1.013736462907, -1.694296030221, 0.801419433611, 1.594354060915), (-0.014538473218, 0.99784458227, -1.801488096896, 0.788855949466, -0.250173500568), (-0.146929002471, 0.978216875168, -1.933878626149, 0.773339070588, -2.528308325846), (0.212411400053, 1.031491291476, -1.574538223625, 0.815455689755, 3.655108945308), (0.172801912976, 1.025618942334, -1.614147710702, 0.810813245791, 2.973521278643), (0.158849406816, 1.023550397811, -1.628100216862, 0.809177937364, 2.733430915973), (0.19707867481, 1.029218121017, -1.589870948868, 0.813658612261, 3.391268204292), (0.170808028319, 1.025323336718, -1.616141595359, 0.810579551834, 2.939211135014), (0.290845648221, 1.043119649323, -1.496103975456, 0.824648603595, 5.004780959279), (-6.686970240576, 0.008615691611, -8.473919864254, 0.006811220611, -115.067292703047), (0.232103237456, 1.03441072702, -1.554846386221, 0.817763678533, 3.99395992518), (-6.722930859202, 0.003284309573, -8.50988048288, 0.002596443567, -115.686091782503), (-5.324541704921, 0.210604069449, -7.111491328599, 0.166495139743, -91.623048529806), (-0.719959631908, 0.893261573468, -2.506909255585, 0.706176812682, -12.388840194979), (-6.658682846018, 0.012809471167, -8.445632469696, 0.010126654711, -114.580532063726)], [(82.884477207213, 1.772681749895, -180.014182582865, 0.513694997074), (82.131415982723, 1.765661416482, -180.767243807355, 0.511660616028), (83.17769237595, 1.775415217214, -179.720967414128, 0.514487112459), (200.55717355848, 2.869672983902, -62.341486231598, 0.831585621703), (144.275553475717, 2.344993548647, -118.623106314361, 0.679541860338), (66.731415982723, 1.622096549461, -196.167243807355, 0.470057799308), (66.731415982723, 1.622096549461, -196.167243807355, 0.470057799308), (106.674312918656, 1.994459970698, -156.224346871422, 0.57796280064), (98.764746985081, 1.920723880994, -164.133912804997, 0.556595253765), (89.051457875514, 1.830172773243, -173.847201914564, 0.530354981909), (76.208520857169, 1.710445854724, -186.690138932909, 0.495660023797), (-81.114733810244, 0.243816495264, -344.013393600322, 0.07065414524), (-100.81228135932, 0.060188196918, -363.710941149398, 0.017441582868), (-107.027636942068, 0.002246203559, -369.926296732146, 0.000650914092)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.09369898792, 0.09369898792, 14.0, 153.0, 14.0), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.180868429644, 0.274567417564, 11.30612244898, 108.0, 11.30612244898), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.13222331048, 0.406790728044, 10.8, 71.0, 10.8), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.117531831538, 0.524322559582, 10.0, 49.5, 10.0), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.065295461965, 0.589618021548, 10.0, 36.5, 10.0), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.045053868756, 0.634671890304, 9.2, 30.0, 9.2), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.061704211557, 0.696376101861, 9.0, 24.5, 9.0), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.035259549461, 0.731635651322, 9.0, 20.0, 9.0), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.013222331048, 0.74485798237, 9.0, 18.0, 9.0), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.068560235064, 0.813418217434, 8.4, 15.0, 8.4), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.186581782566, 1.0, 4.822784810127, 6.5, 4.822784810127)], [('Check', 33, 0.045961002786, 4.443445914465, (2, '0100', 4, 132, 0.021547502449), 0.14155814241, 0.030277641617, 8.538354253835, 0.006320827652, 1.000740834844, 6.748264499571, 0.003180697065, 0.006320827652, 8.624817518248, 0.092784092064, 1.010874792377, 6.788085771794, 0.043001969288, 0.092784092064), ('FAIL', 19, 0.026462395543, 5.239912520379, (6, '01110', 5, 95, 0.015507672217), 0.096112230094, 0.020557289099, 8.536959553696, 0.004926127512, 1.00057736852, 6.747130562041, 0.002046759535, 0.004926127512, 8.536480686695, 0.004447260511, 1.000521242744, 6.747305510425, 0.002221707919, 0.004447260511), ('Optional', 3, 0.004178272981, 7.902877533102, (59, '0011011011', 10, 30, 0.004897159647), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('PASS', 13, 0.018105849582, 5.787400315682, (8, '00100000', 8, 104, 0.016976820111), 0.072631981547, 0.015535136798, 8.532775453278, 0.000742027094, 1.000086969548, 6.746341431773, 0.001257629266, 0.000742027094, 8.506382978723, -0.02565044746, 0.996993630219, 6.736382627783, -0.008701174723, -0.02565044746), ('Path', 12, 0.016713091922, 5.902877533102, (10, '00100010', 8, 96, 0.015670910872), 0.068382667174, 0.014626257835, 8.532775453278, 0.000742027094, 1.000086969548, 6.746173559913, 0.001089757407, 0.000742027094, 8.50566572238, -0.026367703804, 0.996909563935, 6.735083262681, -0.010000539825, -0.026367703804), ('WARN', 14, 0.019498607242, 5.680485111765, (7, '01111', 5, 70, 0.011426705844), 0.076774054808, 0.016421078134, 8.536959553696, 0.004926127512, 1.00057736852, 6.746496363775, 0.001412561269, 0.004926127512, 8.511363636364, -0.02066978982, 0.997577389962, 6.737846384011, -0.007237418495, -0.02066978982), ('action', 4, 0.005571030641, 7.487840033823, (41, '0011001001', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('add_argument', 5, 0.006963788301, 7.165911938936, (33, '0011000001', 10, 50, 0.008161932746), 0.03458935694, 0.007398261487, 8.529986052999, -0.002047373185, 0.999760036901, 6.74428212096, -0.000801681546, -0.002047373185, 8.509116409537, -0.022917016647, 0.997314002946, 6.732050926176, -0.01303287633, -0.022917016647), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (42, '0011001010', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('append', 22, 0.030640668524, 5.028408415186, (4, '01100', 5, 110, 0.01795625204), 0.106795816915, 0.022842384166, 8.536959553696, 0.004926127512, 1.00057736852, 6.747433012532, 0.002349210026, 0.004926127512, 8.551724137931, 0.019690711747, 1.002307856845, 6.754449992292, 0.009366189786, 0.019690711747), ('arg', 3, 0.004178272981, 7.902877533102, (60, '0011011100', 10, 30, 0.004897159647), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('args', 7, 0.009749303621, 6.680485111765, (22, '001010110', 9, 63, 0.01028403526), 0.045144729721, 0.009655933062, 8.531380753138, -0.000652673046, 0.999923503224, 6.745024197634, -5.9604872e-05, -0.000652673046, 8.506329113924, -0.02570431226, 0.996987316976, 6.731585511038, -0.013498291468, -0.02570431226), ('argv', 3, 0.004178272981, 7.902877533102, (61, '0011011101', 10, 30, 0.004897159647), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('attrib', 3, 0.004178272981, 7.902877533102, (62, '0011011110', 10, 30, 0.004897159647), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('b', 7, 0.009749303621, 6.680485111765, (23, '001010111', 9, 63, 0.01028403526), 0.045144729721, 0.009655933062, 8.531380753138, -0.000652673046, 0.999923503224, 6.745024197634, -5.9604872e-05, -0.000652673046, 8.506329113924, -0.02570431226, 0.996987316976, 6.731585511038, -0.013498291468, -0.02570431226), ('base', 3, 0.004178272981, 7.902877533102, (63, '0011011111', 10, 30, 0.004897159647), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('bool', 4, 0.005571030641, 7.487840033823, (43, '0011001011', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('c', 6, 0.008356545961, 6.902877533102, (28, '001011100', 9, 54, 0.008814887365), 0.039983649859, 0.008552038056, 8.529986052999, -0.002047373185, 0.999760036901, 6.744687273059, -0.000396529447, -0.002047373185, 8.50702247191, -0.025010954274, 0.997068582245, 6.731647477201, -0.013436325305, -0.025010954274), ('cand', 4, 0.005571030641, 7.487840033823, (44, '0011001100', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('candidates', 4, 0.005571030641, 7.487840033823, (45, '0011001101', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('check', 10, 0.013927576602, 6.165911938936, (13, '00100101', 8, 80, 0.013059092393), 0.059524853427, 0.012731674411, 8.531380753138, -0.000652673046, 0.999923503224, 6.745788837085, 0.000705034578, -0.000652673046, 8.504237288136, -0.027796138048, 0.996742143794, 6.733029712319, -0.012054090187, -0.027796138048), ('checks', 43, 0.059888579387, 4.061575279121, (1, '1', 1, 43, 0.007019262161), 0.168602488154, 0.03606211289, 8.542538354254, 0.01050492807, 1.001231233816, 6.748804313737, 0.003720511231, 0.01050492807, 8.737777777778, 0.205744351594, 1.024114339609, 6.826936892481, 0.081853089975, 0.205744351594), ('colour', 7, 0.009749303621, 6.680485111765, (24, '001011000', 9, 63, 0.01028403526), 0.045144729721, 0.009655933062, 8.531380753138, -0.000652673046, 0.999923503224, 6.745024197634, -5.9604872e-05, -0.000652673046, 8.506329113924, -0.02570431226, 0.996987316976, 6.731585511038, -0.013498291468, -0.02570431226), ('counts', 10, 0.013927576602, 6.165911938936, (14, '00100110', 8, 80, 0.013059092393), 0.059524853427, 0.012731674411, 8.531380753138, -0.000652673046, 0.999923503224, 6.745788837085, 0.000705034578, -0.000652673046, 8.504237288136, -0.027796138048, 0.996742143794, 6.733029712319, -0.012054090187, -0.027796138048), ('detail', 10, 0.013927576602, 6.165911938936, (15, '00100111', 8, 80, 0.013059092393), 0.059524853427, 0.012731674411, 8.531380753138, -0.000652673046, 0.999923503224, 6.745788837085, 0.000705034578, -0.000652673046, 8.504237288136, -0.027796138048, 0.996742143794, 6.733029712319, -0.012054090187, -0.027796138048), ('diffuse', 4, 0.005571030641, 7.487840033823, (46, '0011001110', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('exc', 4, 0.005571030641, 7.487840033823, (47, '0011001111', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('expected', 5, 0.006963788301, 7.165911938936, (34, '0011000010', 10, 50, 0.008161932746), 0.03458935694, 0.007398261487, 8.529986052999, -0.002047373185, 0.999760036901, 6.74428212096, -0.000801681546, -0.002047373185, 8.509116409537, -0.022917016647, 0.997314002946, 6.732050926176, -0.01303287633, -0.022917016647), ('failed', 5, 0.006963788301, 7.165911938936, (35, '0011000011', 10, 50, 0.008161932746), 0.03458935694, 0.007398261487, 8.529986052999, -0.002047373185, 0.999760036901, 6.74428212096, -0.000801681546, -0.002047373185, 8.509116409537, -0.022917016647, 0.997314002946, 6.732050926176, -0.01303287633, -0.022917016647), ('found', 3, 0.004178272981, 7.902877533102, (64, '00111000000', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('g', 6, 0.008356545961, 6.902877533102, (29, '001011101', 9, 54, 0.008814887365), 0.039983649859, 0.008552038056, 8.529986052999, -0.002047373185, 0.999760036901, 6.744687273059, -0.000396529447, -0.002047373185, 8.50702247191, -0.025010954274, 0.997068582245, 6.731647477201, -0.013436325305, -0.025010954274), ('get', 4, 0.005571030641, 7.487840033823, (48, '0011010000', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('group', 13, 0.018105849582, 5.787400315682, (9, '00100001', 8, 104, 0.016976820111), 0.072631981547, 0.015535136798, 8.532775453278, 0.000742027094, 1.000086969548, 6.746341431773, 0.001257629266, 0.000742027094, 8.506382978723, -0.02565044746, 0.996993630219, 6.736382627783, -0.008701174723, -0.02565044746), ('help', 5, 0.006963788301, 7.165911938936, (36, '0011000100', 10, 50, 0.008161932746), 0.03458935694, 0.007398261487, 8.529986052999, -0.002047373185, 0.999760036901, 6.74428212096, -0.000801681546, -0.002047373185, 8.509116409537, -0.022917016647, 0.997314002946, 6.732050926176, -0.01303287633, -0.022917016647), ('hint', 5, 0.006963788301, 7.165911938936, (37, '0011000101', 10, 50, 0.008161932746), 0.03458935694, 0.007398261487, 8.529986052999, -0.002047373185, 0.999760036901, 6.74428212096, -0.000801681546, -0.002047373185, 8.509116409537, -0.022917016647, 0.997314002946, 6.732050926176, -0.01303287633, -0.022917016647), ('is_file', 10, 0.013927576602, 6.165911938936, (16, '001010000', 9, 90, 0.014691478942), 0.059524853427, 0.012731674411, 8.531380753138, -0.000652673046, 0.999923503224, 6.745788837085, 0.000705034578, -0.000652673046, 8.504237288136, -0.027796138048, 0.996742143794, 6.733029712319, -0.012054090187, -0.027796138048), ('join', 3, 0.004178272981, 7.902877533102, (65, '00111000001', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('len', 4, 0.005571030641, 7.487840033823, (49, '0011010001', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('line', 3, 0.004178272981, 7.902877533102, (66, '00111000010', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('lines', 6, 0.008356545961, 6.902877533102, (30, '001011110', 9, 54, 0.008814887365), 0.039983649859, 0.008552038056, 8.529986052999, -0.002047373185, 0.999760036901, 6.744687273059, -0.000396529447, -0.002047373185, 8.50702247191, -0.025010954274, 0.997068582245, 6.731647477201, -0.013436325305, -0.025010954274), ('link', 7, 0.009749303621, 6.680485111765, (25, '001011001', 9, 63, 0.01028403526), 0.045144729721, 0.009655933062, 8.531380753138, -0.000652673046, 0.999923503224, 6.745024197634, -5.9604872e-05, -0.000652673046, 8.506329113924, -0.02570431226, 0.996987316976, 6.731585511038, -0.013498291468, -0.02570431226), ('list', 12, 0.016713091922, 5.902877533102, (11, '00100011', 8, 96, 0.015670910872), 0.068382667174, 0.014626257835, 8.532775453278, 0.000742027094, 1.000086969548, 6.746173559913, 0.001089757407, 0.000742027094, 8.50566572238, -0.026367703804, 0.996909563935, 6.735083262681, -0.010000539825, -0.026367703804), ('m', 3, 0.004178272981, 7.902877533102, (67, '00111000011', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('matched', 6, 0.008356545961, 6.902877533102, (31, '001011111', 9, 54, 0.008814887365), 0.039983649859, 0.008552038056, 8.529986052999, -0.002047373185, 0.999760036901, 6.744687273059, -0.000396529447, -0.002047373185, 8.50702247191, -0.025010954274, 0.997068582245, 6.731647477201, -0.013436325305, -0.025010954274), ('minimum', 3, 0.004178272981, 7.902877533102, (68, '00111000100', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('missing', 4, 0.005571030641, 7.487840033823, (50, '0011010010', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('model', 3, 0.004178272981, 7.902877533102, (69, '00111000101', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('name', 12, 0.016713091922, 5.902877533102, (12, '00100100', 8, 96, 0.015670910872), 0.068382667174, 0.014626257835, 8.532775453278, 0.000742027094, 1.000086969548, 6.746173559913, 0.001089757407, 0.000742027094, 8.50566572238, -0.026367703804, 0.996909563935, 6.735083262681, -0.010000539825, -0.026367703804), ('ok', 5, 0.006963788301, 7.165911938936, (38, '0011000110', 10, 50, 0.008161932746), 0.03458935694, 0.007398261487, 8.529986052999, -0.002047373185, 0.999760036901, 6.74428212096, -0.000801681546, -0.002047373185, 8.509116409537, -0.022917016647, 0.997314002946, 6.732050926176, -0.01303287633, -0.022917016647), ('os', 3, 0.004178272981, 7.902877533102, (70, '00111000110', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('p', 4, 0.005571030641, 7.487840033823, (51, '0011010011', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('parser', 7, 0.009749303621, 6.680485111765, (26, '001011010', 9, 63, 0.01028403526), 0.045144729721, 0.009655933062, 8.531380753138, -0.000652673046, 0.999923503224, 6.745024197634, -5.9604872e-05, -0.000652673046, 8.506329113924, -0.02570431226, 0.996987316976, 6.731585511038, -0.013498291468, -0.02570431226), ('path', 10, 0.013927576602, 6.165911938936, (17, '001010001', 9, 90, 0.014691478942), 0.059524853427, 0.012731674411, 8.531380753138, -0.000652673046, 0.999923503224, 6.745788837085, 0.000705034578, -0.000652673046, 8.504237288136, -0.027796138048, 0.996742143794, 6.733029712319, -0.012054090187, -0.027796138048), ('plugin', 4, 0.005571030641, 7.487840033823, (52, '0011010100', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('print', 3, 0.004178272981, 7.902877533102, (71, '00111000111', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('proc', 8, 0.011142061281, 6.487840033823, (19, '001010011', 9, 72, 0.011753183154), 0.050106161865, 0.01071712574, 8.531380753138, -0.000652673046, 0.999923503224, 6.745312630125, 0.000228827618, -0.000652673046, 8.505633802817, -0.026399623367, 0.996905822792, 6.731817504412, -0.013266298094, -0.026399623367), ('r', 7, 0.009749303621, 6.680485111765, (27, '001011011', 9, 63, 0.01028403526), 0.045144729721, 0.009655933062, 8.531380753138, -0.000652673046, 0.999923503224, 6.745024197634, -5.9604872e-05, -0.000652673046, 8.506329113924, -0.02570431226, 0.996987316976, 6.731585511038, -0.013498291468, -0.02570431226), ('readme', 3, 0.004178272981, 7.902877533102, (72, '00111001000', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('rel', 9, 0.012534818942, 6.317915032381, (18, '001010010', 9, 81, 0.013222331048), 0.054893043072, 0.011740984002, 8.531380753138, -0.000652673046, 0.999923503224, 6.745564805114, 0.000481002608, -0.000652673046, 8.504936530324, -0.027096895859, 0.996824098722, 6.732308038576, -0.01277576393, -0.027096895859), ('returncode', 4, 0.005571030641, 7.487840033823, (53, '0011010101', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('rgb', 8, 0.011142061281, 6.487840033823, (20, '001010100', 9, 72, 0.011753183154), 0.050106161865, 0.01071712574, 8.531380753138, -0.000652673046, 0.999923503224, 6.745312630125, 0.000228827618, -0.000652673046, 8.505633802817, -0.026399623367, 0.996905822792, 6.731817504412, -0.013266298094, -0.026399623367), ('root', 23, 0.032033426184, 4.964278077766, (3, '0101', 4, 92, 0.015017956252), 0.110226229975, 0.023576109655, 8.538354253835, 0.006320827652, 1.000740834844, 6.74752450437, 0.002440701863, 0.006320827652, 8.558273381295, 0.026239955111, 1.003075463234, 6.757046075386, 0.01196227288, 0.026239955111), ('run', 4, 0.005571030641, 7.487840033823, (54, '0011010110', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('s', 6, 0.008356545961, 6.902877533102, (32, '0011000000', 10, 60, 0.009794319295), 0.039983649859, 0.008552038056, 8.529986052999, -0.002047373185, 0.999760036901, 6.744687273059, -0.000396529447, -0.002047373185, 8.50702247191, -0.025010954274, 0.997068582245, 6.731647477201, -0.013436325305, -0.025010954274), ('shutil', 3, 0.004178272981, 7.902877533102, (73, '00111001001', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('spec', 4, 0.005571030641, 7.487840033823, (55, '0011010111', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('st_size', 3, 0.004178272981, 7.902877533102, (74, '00111001010', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('stat', 3, 0.004178272981, 7.902877533102, (75, '00111001011', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('status', 5, 0.006963788301, 7.165911938936, (39, '0011000111', 10, 50, 0.008161932746), 0.03458935694, 0.007398261487, 8.529986052999, -0.002047373185, 0.999760036901, 6.74428212096, -0.000801681546, -0.002047373185, 8.509116409537, -0.022917016647, 0.997314002946, 6.732050926176, -0.01303287633, -0.022917016647), ('str', 21, 0.029247910864, 5.095522611044, (5, '01101', 5, 105, 0.017140058766), 0.103302074872, 0.022095113344, 8.536959553696, 0.004926127512, 1.00057736852, 6.747337160717, 0.002253358211, 0.004926127512, 8.546628407461, 0.014594981277, 1.00171060995, 6.751958449588, 0.006874647082, 0.014594981277), ('strict', 4, 0.005571030641, 7.487840033823, (56, '0011011000', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('subprocess', 4, 0.005571030641, 7.487840033823, (57, '0011011001', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('tail', 3, 0.004178272981, 7.902877533102, (76, '00111001100', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('text', 5, 0.006963788301, 7.165911938936, (40, '0011001000', 10, 50, 0.008161932746), 0.03458935694, 0.007398261487, 8.529986052999, -0.002047373185, 0.999760036901, 6.74428212096, -0.000801681546, -0.002047373185, 8.509116409537, -0.022917016647, 0.997314002946, 6.732050926176, -0.01303287633, -0.022917016647), ('tool', 4, 0.005571030641, 7.487840033823, (58, '0011011010', 10, 40, 0.006529546197), 0.028914625114, 0.006184502296, 8.529986052999, -0.002047373185, 0.999760036901, 6.74377371374, -0.001310088766, -0.002047373185, 8.511204481793, -0.020828944391, 0.997558736194, 6.732862933377, -0.012220869129, -0.020828944391), ('tuple', 3, 0.004178272981, 7.902877533102, (77, '00111001101', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('validator', 3, 0.004178272981, 7.902877533102, (78, '00111001110', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('visual', 3, 0.004178272981, 7.902877533102, (79, '00111001111', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('visuals', 3, 0.004178272981, 7.902877533102, (80, '00111010000', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('w', 3, 0.004178272981, 7.902877533102, (81, '00111010001', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('which', 3, 0.004178272981, 7.902877533102, (82, '00111010010', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897), ('world', 8, 0.011142061281, 6.487840033823, (21, '001010101', 9, 72, 0.011753183154), 0.050106161865, 0.01071712574, 8.531380753138, -0.000652673046, 0.999923503224, 6.745312630125, 0.000228827618, -0.000652673046, 8.505633802817, -0.026399623367, 0.996905822792, 6.731817504412, -0.013266298094, -0.026399623367), ('wrong', 3, 0.004178272981, 7.902877533102, (83, '00111010011', 11, 33, 0.005386875612), 0.022887983066, 0.004895473597, 8.528591352859, -0.003442073325, 0.999596570577, 6.74308999687, -0.001993805636, -0.003442073325, 8.513286713287, -0.018746712897, 0.997802784874, 6.734185324556, -0.01089847795, -0.018746712897)], (83, (-0.016133186742, -0.020828944391, -0.027796138048, 0.205744351594), (-0.001358424924, -0.002047373185, -0.003442073325, 0.01050492807)), ((0, 77, 0, 1, 4, 1), ([], ['Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], [], ['FAIL'], ['Check', 'append', 'root', 'str'], ['checks']), [('checks', 43, 4.061575279121, 1, 0.205744351594, 0.01050492807), ('Check', 33, 4.443445914465, 2, 0.092784092064, 0.006320827652), ('root', 23, 4.964278077766, 3, 0.026239955111, 0.006320827652), ('append', 22, 5.028408415186, 4, 0.019690711747, 0.004926127512), ('str', 21, 5.095522611044, 5, 0.014594981277, 0.004926127512), ('FAIL', 19, 5.239912520379, 6, 0.004447260511, 0.004926127512), ('WARN', 14, 5.680485111765, 7, -0.02066978982, 0.004926127512), ('PASS', 13, 5.787400315682, 8, -0.02565044746, 0.000742027094), ('group', 13, 5.787400315682, 9, -0.02565044746, 0.000742027094), ('Path', 12, 5.902877533102, 10, -0.026367703804, 0.000742027094)], [('Optional', 3, 7.902877533102, 59, -0.018746712897, -0.003442073325), ('arg', 3, 7.902877533102, 60, -0.018746712897, -0.003442073325), ('argv', 3, 7.902877533102, 61, -0.018746712897, -0.003442073325), ('attrib', 3, 7.902877533102, 62, -0.018746712897, -0.003442073325), ('base', 3, 7.902877533102, 63, -0.018746712897, -0.003442073325), ('found', 3, 7.902877533102, 64, -0.018746712897, -0.003442073325), ('join', 3, 7.902877533102, 65, -0.018746712897, -0.003442073325), ('line', 3, 7.902877533102, 66, -0.018746712897, -0.003442073325), ('m', 3, 7.902877533102, 67, -0.018746712897, -0.003442073325), ('minimum', 3, 7.902877533102, 68, -0.018746712897, -0.003442073325)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-elias inventory")
 if any("identifier-elias" in t for t in md_texts): p.append("md identifier-elias anchor divergence")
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
  self.assertTrue(problems(src,["identifier-elias"]))
if __name__=="__main__": unittest.main()
