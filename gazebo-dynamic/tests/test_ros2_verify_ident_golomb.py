import ast,collections,math,os,unittest
# Distinct case-sensitively; Golomb/Rice rank-coding profile.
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
 base=Bgol0/N if N else 0.0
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
 def q7of(vals,q):
  sv=sorted(vals)
  if not sv: return 0.0
  h=(len(sv)-1)*q; lo=int(math.floor(h)); hi=min(lo+1,len(sv)-1)
  return sv[lo]+(h-lo)*(sv[hi]-sv[lo])
 deciles=[r12(q7of(lens0,q/10)) for q in range(1,10)]
 ideal=lens0
 qs=[r//m_star0 for r in ranks0]; rems=[r%m_star0 for r in ranks0]
 unary_tot=sum(q+1 for q in qs); rem_tot=Bgol0-unary_tot
 prof_m=[1,2,3,4,5,6,8,10,12,16,24,32,48,64]
 sorted_m=sorted(totals_m0.items(),key=lambda kv:(kv[1],kv[0]))
 second_m,second_B=sorted_m[1] if len(sorted_m)>1 else (m_star0,Bgol0)
 rice=min(((k,totals_m0[1<<k]) for k in range(0,7)),key=lambda kv:(kv[1],kv[0]))
 # k up to 10 but totals only to 64; compute extra
 def B_of_m(m): return sum(freq[v]*length0(rank0[v],m) for v in freq)
 rice_all=[(k,B_of_m(1<<k)) for k in range(0,11)]
 rice=min(rice_all,key=lambda kv:(kv[1],kv[0]))
 mean_rank=sum(ranks0)/N if N else 0.0
 m_geo=max(1,round(math.log(2)/-math.log(mean_rank/(mean_rank+1)))) if mean_rank>0 else 1
 def elias_gamma(v):
  return 2*(v.bit_length()-1)+1
 def elias_delta(v):
  bl=v.bit_length(); return elias_gamma(bl)+(bl-1)
 def elias_omega(v):
  total=1; k=v
  while k>1:
   total+=k.bit_length(); k=k.bit_length()-1
  return total
 def fib_len(v):
  fibs=[1,2]
  while fibs[-1]<=v: fibs.append(fibs[-1]+fibs[-2])
  return len(fibs)
 universal={}
 for nm,fn in (("gamma",elias_gamma),("delta",elias_delta),
  ("omega",elias_omega),("fib",fib_len)):
  tot=sum(fn(rank0[v]+1)*freq[v] for v in freq)
  universal[nm]=tot
 unary_rank_tot=sum((rank0[v]+1)*freq[v] for v in freq)
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  m_star0,Bgol0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,unary_tot,unary_tot/Bgol0 if Bgol0 else 0.0,
  rem_tot,rem_tot/Bgol0 if Bgol0 else 0.0,mean_rank,
  second_m,second_B,second_B-Bgol0,rice[0],rice[1],rice[1]/N if N else 0.0,
  rice[1]/N-base if N else 0.0,(rice[1]/N)/base if N and base else 0.0,
  m_geo,B_of_m(m_geo),B_of_m(m_geo)/N if N else 0.0,
  universal["gamma"],universal["gamma"]/N if N else 0.0,
  universal["delta"],universal["delta"]/N if N else 0.0,
  universal["omega"],universal["omega"]/N if N else 0.0,
  universal["fib"],universal["fib"]/N if N else 0.0,
  unary_rank_tot,unary_rank_tot/N if N else 0.0,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N,
  Bdmc0/N if N else 0.0,len(states0),Brans0/N if N else 0.0,E0,
  Btans0/N if N else 0.0,Et0))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0,Bppm0,Bctw0,Brep0,Bdmc0,Brans0,Btans0)
 comp_rows=[tuple(r12(v) for v in (Bgol0-Tx,Bgol0/Tx if Tx else 0.0,Tx-Bgol0)) for Tx in totals]
 def sym_row(v):
  l=length0(rank0[v],m_star0)
  return (v,rank0[v],freq[v],r12(ps[v]),codeword0(rank0[v],m_star0),l,
   l*freq[v],r12(l*freq[v]/Bgol0) if Bgol0 else 0.0)
 dist=(stats(lens0),deciles,sorted(collections.Counter(lens0).items()),
  [(q,c,r12(c/N)) for q,c in sorted(collections.Counter(qs).items())],
  stats(qs),
  [(r,c,r12(c/N)) for r,c in sorted(collections.Counter(rems).items())],
  tuple(r12(v) for v in (sum(rems)/N if N else 0.0,min(rems) if rems else 0,max(rems) if rems else 0)),
  [sym_row(v) for v in sorted(freq,key=lambda v:(-freq[v],v))[:10]],
  [sym_row(v) for v in sorted(freq,key=lambda v:(freq[v],v))[:10]],
  [(m,r12(totals_m0[m]/N) if N else 0.0) for m in prof_m],
  [(k,r12(Bv/N) if N else 0.0) for k,Bv in rice_all],
  gdec_ok)
 cw_top=[(i+1,x[i],freq[x[i]],rank0[x[i]],qs[i],rems[i],
  codeword0(rank0[x[i]],m_star0),lens0[i]) for i in range(min(10,N))]
 cw_bot=[(i+1,x[i],freq[x[i]],rank0[x[i]],qs[i],rems[i],
  codeword0(rank0[x[i]],m_star0),lens0[i]) for i in range(max(0,N-10),N)]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  cum=sum(lens0[:k])
  row=[k,cum,cum/k if k else 0.0]
  row+=[cum/k-prev,(cum/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cum/k
 merges=pref
 def var_row(seq,**kw):
  out=golomb(seq,**kw)
  ms2,B2,ok2=out[0],out[1],out[5]
  n=len(seq)
  return tuple(r12(v) for v in (ms2,B2/n if n else 0.0,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,order="asc"),var_row(x,order="fasc"),
  var_row(x,order="first"),var_row(x,order="last"),
  var_row(x,m_fixed=1),var_row(x,m_fixed=2),var_row(x,m_fixed=4),
  var_row(x,m_fixed=8),var_row(x,m_fixed=16),var_row(x,m_fixed=32),
  var_row(x,unary_one=True),var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Bgol0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Bgol0/(2*N) if N else 0.0))]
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
  out=golomb(seq2); ms2,B2=out[0],out[1]
  n2=len(seq2)
  sens.append(tuple(r12(v) for v in (B2/n2 if n2 else 0.0,
   (B2/n2-base) if n2 else 0.0,(B2/n2)/base if n2 and base else 0.0,ms2)))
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
 ent_comps=[(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   r12(ib/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib/sum(ideal) if ideal else 0.0)),r12(ib/(k*obs)) if obs else 0.0,r12(sum(rank0[v] for v in ids_k)/len(ids_k)) if ids_k else 0.0,r12(sum(qs[i] for i in range(N) if x[i] in ids_k)/(k*obs)) if obs else 0.0))
  _cum_cov[0]+=ib/sum(ideal) if ideal else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(ideal[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib_g/sum(ideal) if ideal else 0.0)),r12(ib_g/gttok) if gttok else 0.0,r12(sum(rank0[v] for v in ids_g)/len(ids_g)) if ids_g else 0.0,r12(sum(qs[i] for i in range(N) if x[i] in ids_g)/gttok) if gttok else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   out=golomb(seq2); ms2,B2=out[0],out[1]
   return Hb2,B2/N2 if N2 else 0.0,ms2,ms2-m_star0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(rank0[v],codeword0(rank0[v],m_star0),length0(rank0[v],m_star0),r12(f*length0(rank0[v],m_star0)/Bgol0) if Bgol0 else 0.0),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(At),r12(Rt)))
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 19, 2205, 6.193820224719, 0.129934452996, 1.021427589154, 0.979021920514, 708, 0.321088435374, 1497, 0.678911564626, 25.955056179775, 20, 2205, 0, 4, 2218, 6.230337078652, 0.036516853933, 1.00589569161, 18, 2206, 6.196629213483, 2826, 7.938202247191, 2755, 7.738764044944, 3096, 8.696629213483, 2456, 6.898876404494, 9596, 26.955056179775, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14, 6.134831460674, 269, 6.095505617978, 2158), [(-287, 0.884831460674, 287), (-643, 0.77422752809, 643), (29.0, 1.013327205882, -29.0), (46.256665266521, 1.021427589154, -46.256665266521), (44.256665266521, 1.020482148229, -44.256665266521), (-615, 0.781914893617, 615), (68.198425932584, 1.031916124904, -68.198425932584), (-166.530094313088, 0.929779472454, 166.530094313088), (-31.674056797218, 0.985838769533, 31.674056797218), (-403, 0.845475460123, 403), (-390.102569979442, 0.849677398307, 390.102569979442), (21, 1.009615384615, -21), (35, 1.016129032258, -35)], ((6.193820224719, 6.0, 1.385748494146, 5, 10), [5.0, 5.0, 5.0, 5.0, 6.0, 6.0, 7.0, 7.0, 8.0], [(5, 155), (6, 84), (7, 51), (8, 36), (9, 19), (10, 11)], [(0, 186, 0.522471910112), (1, 71, 0.199438202247), (2, 45, 0.126404494382), (3, 30, 0.084269662921), (4, 19, 0.053370786517), (5, 5, 0.01404494382)], (0.988764044944, 0.0, 1.300340335939, 0, 5), [(0, 35, 0.098314606742), (1, 28, 0.078651685393), (2, 27, 0.075842696629), (3, 26, 0.073033707865), (4, 24, 0.067415730337), (5, 23, 0.064606741573), (6, 21, 0.058988764045), (7, 18, 0.050561797753), (8, 18, 0.050561797753), (9, 17, 0.047752808989), (10, 17, 0.047752808989), (11, 15, 0.042134831461), (12, 14, 0.039325842697), (13, 13, 0.036516853933), (14, 12, 0.033707865169), (15, 12, 0.033707865169), (16, 12, 0.033707865169), (17, 12, 0.033707865169), (18, 12, 0.033707865169)], (7.168539325843, 0, 18), [('errors', 0, 23, 0.064606741573, '10000', 5, 115, 0.052154195011), ('append', 1, 16, 0.044943820225, '10001', 5, 80, 0.036281179138), ('rel', 2, 16, 0.044943820225, '10010', 5, 80, 0.036281179138), ('root', 3, 15, 0.042134831461, '10011', 5, 75, 0.034013605442), ('str', 4, 13, 0.036516853933, '10100', 5, 65, 0.02947845805), ('warnings', 5, 13, 0.036516853933, '10101', 5, 65, 0.02947845805), ('REQUIRED', 6, 11, 0.030898876404, '10110', 5, 55, 0.024943310658), ('ok', 7, 9, 0.025280898876, '10111', 5, 45, 0.020408163265), ('sorted', 8, 9, 0.025280898876, '11000', 5, 45, 0.020408163265), ('Path', 9, 8, 0.022471910112, '11001', 5, 40, 0.018140589569)], [('ArgumentParser', 68, 1, 0.002808988764, '00011011', 8, 8, 0.003628117914), ('JSONDecodeError', 69, 1, 0.002808988764, '00011100', 8, 8, 0.003628117914), ('OSError', 70, 1, 0.002808988764, '000111010', 9, 9, 0.004081632653), ('TemporaryDirectory', 71, 1, 0.002808988764, '000111011', 9, 9, 0.004081632653), ('__doc__', 72, 1, 0.002808988764, '000111100', 9, 9, 0.004081632653), ('__file__', 73, 1, 0.002808988764, '000111101', 9, 9, 0.004081632653), ('__name__', 74, 1, 0.002808988764, '000111110', 9, 9, 0.004081632653), ('action', 75, 1, 0.002808988764, '000111111', 9, 9, 0.004081632653), ('any', 76, 1, 0.002808988764, '000010000', 9, 9, 0.004081632653), ('argparse', 77, 1, 0.002808988764, '000010001', 9, 9, 0.004081632653)], [(1, 26.955056179775), (2, 14.738764044944), (3, 10.97191011236), (4, 9.134831460674), (5, 8.182584269663), (6, 7.561797752809), (8, 6.851123595506), (10, 6.52808988764), (12, 6.348314606742), (16, 6.230337078652), (24, 6.216292134831), (32, 6.452247191011), (48, 6.63202247191), (64, 7.112359550562)], [(0, 26.955056179775), (1, 14.738764044944), (2, 9.134831460674), (3, 6.851123595506), (4, 6.230337078652), (5, 6.452247191011), (6, 7.112359550562), (7, 8.0), (8, 9.0), (9, 10.0), (10, 11.0)], True), [(1, 'EXPECTED_SUBSCRIBE', 4, 21, 1, 2, '010010', 6), (2, 'EXPECTED_PUBLISH', 5, 14, 0, 14, '111011', 6), (3, 'EXPECTED_SUBSCRIBE', 4, 21, 1, 2, '010010', 6), (4, 'ROS2_ARTIFACT_NAMES', 2, 45, 2, 7, '0010111', 7), (5, 'ROS2_ARTIFACT_SUFFIXES', 2, 46, 2, 8, '0011000', 7), (6, 'REQUIRED', 11, 6, 0, 6, '10110', 5), (7, 'read', 6, 13, 0, 13, '111010', 6), (8, 'root', 15, 3, 0, 3, '10011', 5), (9, 'Path', 8, 9, 0, 9, '11001', 5), (10, 'rel', 16, 2, 0, 2, '10010', 5)], [(347, 'errors', 23, 0, 0, 0, '10000', 5), (348, 'error', 2, 52, 2, 14, '00111011', 8), (349, 'errors', 23, 0, 0, 0, '10000', 5), (350, 'print', 7, 12, 0, 12, '11100', 5), (351, 'error', 2, 52, 2, 14, '00111011', 8), (352, 'print', 7, 12, 0, 12, '11100', 5), (353, '__name__', 1, 74, 3, 17, '000111110', 9), (354, 'exit', 1, 84, 4, 8, '000011000', 9), (355, 'sys', 1, 95, 5, 0, '0000010000', 10), (356, 'main', 5, 18, 0, 18, '111111', 6)], (), (), [(1, 6, 6.0, 0.0, 0.0), (2, 12, 6.0, 0.0, 1.0), (4, 25, 6.25, 0.25, 1.041666666667), (8, 48, 6.0, -0.25, 0.96), (16, 93, 5.8125, -0.1875, 0.96875), (32, 177, 5.53125, -0.28125, 0.951612903226), (64, 364, 5.6875, 0.15625, 1.028248587571), (128, 762, 5.953125, 0.265625, 1.046703296703), (256, 1540, 6.015625, 0.0625, 1.010498687664), (356, 2205, 6.193820224719, 0.178195224719, 1.02962206333)], [(35, 7.148876404494, 0.955056179775, 1.154195011338, 1), (36, 7.626404494382, 1.432584269663, 1.231292517007, 1), (22, 6.601123595506, 0.407303370787, 1.065759637188, 1), (32, 7.162921348315, 0.969101123596, 1.156462585034, 1), (1, 26.955056179775, 20.761235955056, 4.351927437642, 1), (2, 14.738764044944, 8.544943820225, 2.379591836735, 1), (4, 9.134831460674, 2.941011235955, 1.474829931973, 1), (8, 6.851123595506, 0.657303370787, 1.10612244898, 1), (16, 6.230337078652, 0.036516853933, 1.00589569161, 1), (32, 6.452247191011, 0.258426966292, 1.041723356009, 1), (19, 6.193820224719, 0.0, 1.0, 1), (19, 6.193820224719, 0.0, 1.0, 1), (14, 5.766853932584, -0.426966292135, 0.931065759637, 1), (13, 5.848765432099, -0.34505479262, 0.944290473391, 1), (14, 5.766853932584, -0.426966292135, 0.931065759637, 1), (15, 5.615168539326, -0.578651685393, 0.906575963719, 1), (15, 6.078651685393, -0.115168539326, 0.981405895692, 1), (15, 6.230337078652, 0.036516853933, 1.00589569161, 1)], 0.5979897507806657, [], [(6.204481792717, 0.010661567998, 1.00172132345, 19), (6.183098591549, -0.01072163317, 0.998268978953, 19)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.225082533188, 1495.811615648362, 4.252341130177, 186.456591570625, 5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.031619846254, 1.005214452819, -0.098314606742, 0.984126984127, 0.423366821124), (2151.936114228277, 355.877416105537, 2151.806179775281, 348.41179138322, 28812.864699464484), (0.070945688951, 1.011699707353, -0.058988764045, 0.990476190476, 0.949911348779), (262.936114228277, 44.360993944573, 262.806179775281, 43.430385487528, 3520.523975489461), (1.225728188893, 1.202135764926, 1.095793735897, 1.176917265297, 16.411611957897), (7.936114228277, 2.308750614216, 7.806179775281, 2.260317460317, 106.25881687981), (1.261956924906, 1.208110273249, 1.13202247191, 1.182766439909, 16.896688472049), (-5.148155434645, 0.151013784156, -5.27808988764, 0.147845804989, -68.930069535741), (0.218906522651, 1.036100040616, 0.088972069655, 1.014364651609, 2.93099965992), (0.597715616797, 1.098569735529, 0.467781163801, 1.075523852296, 8.002978843865), (-4.061076782959, 0.330284748783, -4.191011235955, 0.32335600907, -54.374874378416), (-0.061634159174, 0.989835864082, -0.19156861217, 0.969071008647, -0.825236714702), (-5.178731710099, 0.145971427389, -5.308666163094, 0.142909227183, -69.339463700301), (1.857462542883, 1.306315556197, 1.727528089888, 1.278911564626, 24.870077033685), (-1.183196576925, 0.804878155449, -1.313131029921, 0.787993357527, -15.842144503458), (0.048473778839, 1.007993847619, -0.081460674157, 0.986848072562, 0.649028761547), (-6.015411992885, 0.007993847619, -6.145346445881, 0.007826152048, -80.542006203878), (0.458586138389, 1.075625787763, 0.328651685393, 1.05306122449, 6.140135978523), (0.936114228277, 1.154375307108, 0.806179775281, 1.130158730159, 12.533890957192), (-0.0, 1.0, -0.129934452996, 0.979021920514, -0.0), (0.005617977528, 1.000926464933, -0.124316475468, 0.979928949993, 0.075220646808), (0.478011526451, 1.078829243235, 0.348077073455, 1.056197477619, 6.400227843829), (-0.552504742093, 0.908886024095, -0.682439195089, 0.889819340838, -7.397638003508), (0.209358937095, 1.034525541044, 0.079424484099, 1.012823182013, 2.803164410067), (-0.200160245632, 0.96699142214, -0.330094698628, 0.946705799224, -2.68000059922), (0.185427390534, 1.030578971556, 0.055492937538, 1.008959403974, 2.48273834883), (0.105689165948, 1.017429280486, -0.024245287048, 0.996085568168, 1.415101321329), (0.0, 1.0, -0.129934452996, 0.979021920514, 0.0), (0.132422115864, 1.021837831524, 0.002487662868, 1.000401636273, 1.773036142836), (-0.386176480156, 0.936315343875, -0.516110933152, 0.916673246167, -5.170623142241), (0.323094682086, 1.05328178898, 0.19316022909, 1.031185959889, 4.326003592074), (-0.179917979484, 0.970329589597, -0.309852432479, 0.949973938339, -2.408971328464), (0.068375938267, 1.011275927819, -0.061558514729, 0.990061301023, 0.915504249847), (-0.03606102124, 0.994053149647, -0.165995474235, 0.973199823661, -0.482830934911), (-0.165055669796, 0.972780544356, -0.294990122791, 0.952373476774, -2.209975774957), (0.194371837518, 1.03205400709, 0.064437384522, 1.010403496095, 2.602498010404), (0.20059945091, 1.033081007536, 0.070664997914, 1.011408952044, 2.685881239524), (0.182542676731, 1.030103251216, 0.052608223735, 1.008493663333, 2.444114122042), (0.286619376895, 1.047266618747, 0.156684923899, 1.025296976376, 3.837625695358), (0.23295597089, 1.038416945777, 0.103021517894, 1.016632952549, 3.119111587846), (0.300947414782, 1.049629466338, 0.171012961787, 1.027610255962, 4.029467736727), (-5.989199129604, 0.012316630776, -6.1191335826, 0.012058251517, -80.191034965426), (0.283846761709, 1.046809384674, 0.153912308713, 1.024849334196, 3.80050238779), (-6.032763373653, 0.005132418261, -6.162697826649, 0.005024749983, -80.774328614906), (-4.652313128904, 0.232783514723, -4.7822475819, 0.227900163648, -62.291100482196), (-0.529216437397, 0.912726516079, -0.659150890392, 0.893579266676, -7.085824484574), (-5.970677946048, 0.015370973198, -6.100612399044, 0.015048519701, -79.94304974302)], [(55.363120125424, 1.827578215845, 49.058409660435, 1.670174331904), (53.768917226873, 1.803747774434, 47.464206761884, 1.648396335637), (64.253372458864, 1.960471361098, 57.948661993875, 1.791621785241), (114.682513718101, 2.71429554325, 108.377803253112, 2.480521329394), (80.511444023072, 2.203500038451, 74.206733558083, 2.013719124393), (54.102250560206, 1.808730503093, 47.797540095218, 1.652949916675), (54.102250560206, 1.808730503093, 47.797540095218, 1.652949916675), (65.012362919757, 1.971816891662, 58.707652454768, 1.801990158953), (74.026225872756, 2.106557791445, 67.721515407767, 1.92512622521), (48.870747454563, 1.730529021736, 42.566036989575, 1.581483696654), (42.978793770083, 1.642455002298, 36.674083305094, 1.500995230936), (-50.046486925309, 0.251895805996, -56.351197390298, 0.23020076834), (-61.597760039762, 0.079225227222, -67.902470504751, 0.072401793696), (-66.616850563389, 0.004198928645, -72.921561028378, 0.003837287391)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.134693877551, 0.134693877551, 9.28125, 83.5, 3.90625), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.161451247166, 0.296145124717, 7.739130434783, 56.0, 2.478260869565), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.131972789116, 0.428117913832, 6.928571428571, 37.5, 1.5), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.108843537415, 0.536961451247, 6.0, 25.5, 1.0), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.095238095238, 0.632199546485, 6.0, 17.0, 0.285714285714), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.016326530612, 0.648526077098, 6.0, 13.0, 0.0), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.031746031746, 0.680272108844, 5.0, 11.5, 0.0), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.036281179138, 0.716553287982, 5.0, 9.5, 0.0), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.040816326531, 0.757369614512, 5.0, 7.5, 0.0), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.757369614512, 0.0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.242630385488, 1.0, 5.0, 3.0, 0.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (14, '111011', 6, 0.013605442177), 0.059908607, 0.014253212128, 6.194366197183, 0.000545972464, 1.000088147935, 6.063201619417, -0.000684152306, 19, 0, 0.000545972464, 6.176638176638, -0.017182048081, 0.997225936908, 6.042198655586, -0.021687116137, 19, 0, -0.017182048081), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (21, '010010', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('Path', 8, 0.022471910112, 5.475733430966, (9, '11001', 5, 0.018140589569), 0.085291891892, 0.020292300035, 6.197183098592, 0.003362873872, 1.000542940181, 6.065282957646, 0.001397185922, 19, 0, 0.003362873872, 6.181034482759, -0.01278574196, 0.997935726015, 6.044616580071, -0.019269191652, 20, 1, -0.01278574196), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (6, '10110', 5, 0.024943310658), 0.107436488872, 0.025560852487, 6.197183098592, 0.003362873872, 1.000542940181, 6.066651834577, 0.002766062854, 19, 0, 0.003362873872, 6.191304347826, -0.002515876893, 0.999593808538, 6.052006120113, -0.01187965161, 20, 1, -0.002515876893), ('_', 3, 0.008426966292, 6.890770930245, (31, '011100', 6, 0.008163265306), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('append', 16, 0.044943820225, 4.475733430966, (1, '10001', 5, 0.036281179138), 0.139431101511, 0.033172880603, 6.197183098592, 0.003362873872, 1.000542940181, 6.0682354239, 0.004349652177, 19, 0, 0.003362873872, 6.208823529412, 0.015003304693, 1.002422302254, 6.072279857636, 0.008394085913, 20, 1, 0.015003304693), ('args', 4, 0.011235955056, 6.475733430966, (22, '010011', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('artifacts', 4, 0.011235955056, 6.475733430966, (23, '010100', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('base', 5, 0.01404494382, 6.153805336079, (15, '111100', 6, 0.013605442177), 0.059908607, 0.014253212128, 6.194366197183, 0.000545972464, 1.000088147935, 6.063201619417, -0.000684152306, 19, 0, 0.000545972464, 6.176638176638, -0.017182048081, 0.997225936908, 6.042198655586, -0.021687116137, 19, 0, -0.017182048081), ('bool', 3, 0.008426966292, 6.890770930245, (32, '0111010', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('check', 5, 0.01404494382, 6.153805336079, (16, '111101', 6, 0.013605442177), 0.059908607, 0.014253212128, 6.194366197183, 0.000545972464, 1.000088147935, 6.063201619417, -0.000684152306, 19, 0, 0.000545972464, 6.176638176638, -0.017182048081, 0.997225936908, 6.042198655586, -0.021687116137, 19, 0, -0.017182048081), ('documented', 3, 0.008426966292, 6.890770930245, (33, '0111011', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('dst', 3, 0.008426966292, 6.890770930245, (34, '0111100', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('errors', 23, 0.064606741573, 3.952171474909, (0, '10000', 5, 0.052154195011), 0.176986066975, 0.04210780525, 6.197183098592, 0.003362873872, 1.000542940181, 6.069750320557, 0.005864548834, 19, 0, 0.003362873872, 6.234234234234, 0.040414009515, 1.006524892239, 6.113384848449, 0.049499076726, 20, 1, 0.040414009515), ('failures', 5, 0.01404494382, 6.153805336079, (17, '111110', 6, 0.013605442177), 0.059908607, 0.014253212128, 6.194366197183, 0.000545972464, 1.000088147935, 6.063201619417, -0.000684152306, 19, 0, 0.000545972464, 6.176638176638, -0.017182048081, 0.997225936908, 6.042198655586, -0.021687116137, 19, 0, -0.017182048081), ('findall', 3, 0.008426966292, 6.890770930245, (35, '0111101', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('list', 7, 0.019662921348, 5.668378508909, (11, '11011', 5, 0.015873015873), 0.077256022676, 0.018380438714, 6.194366197183, 0.000545972464, 1.000088147935, 6.064700405264, 0.000814633541, 20, 1, 0.000545972464, 6.177650429799, -0.01616979492, 0.997389366444, 6.043168377395, -0.020717394328, 20, 1, -0.01616979492), ('main', 5, 0.01404494382, 6.153805336079, (18, '111111', 6, 0.013605442177), 0.059908607, 0.014253212128, 6.194366197183, 0.000545972464, 1.000088147935, 6.063201619417, -0.000684152306, 19, 0, 0.000545972464, 6.176638176638, -0.017182048081, 0.997225936908, 6.042198655586, -0.021687116137, 19, 0, -0.017182048081), ('missing', 4, 0.011235955056, 6.475733430966, (24, '010101', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('name', 4, 0.011235955056, 6.475733430966, (25, '010110', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('needle', 3, 0.008426966292, 6.890770930245, (36, '0111110', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('ok', 9, 0.025280898876, 5.305808429524, (7, '10111', 5, 0.020408163265), 0.092975717364, 0.022120404542, 6.197183098592, 0.003362873872, 1.000542940181, 6.065792280089, 0.001906508366, 19, 0, 0.003362873872, 6.184438040346, -0.009382184373, 0.998485234632, 6.046606141692, -0.017279630031, 20, 1, -0.009382184373), ('parser', 4, 0.011235955056, 6.475733430966, (26, '010111', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('path', 8, 0.022471910112, 5.475733430966, (10, '11010', 5, 0.018140589569), 0.085291891892, 0.020292300035, 6.197183098592, 0.003362873872, 1.000542940181, 6.065282957646, 0.001397185922, 19, 0, 0.003362873872, 6.181034482759, -0.01278574196, 0.997935726015, 6.044616580071, -0.019269191652, 20, 1, -0.01278574196), ('print', 7, 0.019662921348, 5.668378508909, (12, '11100', 5, 0.015873015873), 0.077256022676, 0.018380438714, 6.194366197183, 0.000545972464, 1.000088147935, 6.064700405264, 0.000814633541, 20, 1, 0.000545972464, 6.177650429799, -0.01616979492, 0.997389366444, 6.043168377395, -0.020717394328, 20, 1, -0.01616979492), ('published', 3, 0.008426966292, 6.890770930245, (37, '0111111', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (27, '011000', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('re', 5, 0.01404494382, 6.153805336079, (19, '010000', 6, 0.013605442177), 0.059908607, 0.014253212128, 6.194366197183, 0.000545972464, 1.000088147935, 6.063201619417, -0.000684152306, 19, 0, 0.000545972464, 6.176638176638, -0.017182048081, 0.997225936908, 6.042198655586, -0.021687116137, 19, 0, -0.017182048081), ('read', 6, 0.016853932584, 5.890770930245, (13, '111010', 6, 0.016326530612), 0.068817493173, 0.016372778094, 6.194366197183, 0.000545972464, 1.000088147935, 6.064019912531, 0.000134140808, 19, 0, 0.000545972464, 6.177142857143, -0.016677367576, 0.997307418205, 6.042331135586, -0.021554636137, 19, 0, -0.016677367576), ('read_text', 3, 0.008426966292, 6.890770930245, (38, '0010000', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('rel', 16, 0.044943820225, 4.475733430966, (2, '10010', 5, 0.036281179138), 0.139431101511, 0.033172880603, 6.197183098592, 0.003362873872, 1.000542940181, 6.0682354239, 0.004349652177, 19, 0, 0.003362873872, 6.208823529412, 0.015003304693, 1.002422302254, 6.072279857636, 0.008394085913, 20, 1, 0.015003304693), ('replace', 3, 0.008426966292, 6.890770930245, (39, '0010001', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('root', 15, 0.042134831461, 4.568842835358, (3, '10011', 5, 0.034013605442), 0.133435977377, 0.031746545051, 6.197183098592, 0.003362873872, 1.000542940181, 6.067964294208, 0.004078522485, 19, 0, 0.003362873872, 6.205278592375, 0.011458367656, 1.001849967749, 6.067544621821, 0.003658850097, 20, 1, 0.011458367656), ('s', 5, 0.01404494382, 6.153805336079, (20, '010001', 6, 0.013605442177), 0.059908607, 0.014253212128, 6.194366197183, 0.000545972464, 1.000088147935, 6.063201619417, -0.000684152306, 19, 0, 0.000545972464, 6.176638176638, -0.017182048081, 0.997225936908, 6.042198655586, -0.021687116137, 19, 0, -0.017182048081), ('sdf', 4, 0.011235955056, 6.475733430966, (28, '011001', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('self_test', 3, 0.008426966292, 6.890770930245, (40, '0010010', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('set', 3, 0.008426966292, 6.890770930245, (41, '0010011', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('shutil', 3, 0.008426966292, 6.890770930245, (42, '0010100', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('sorted', 9, 0.025280898876, 5.305808429524, (8, '11000', 5, 0.020408163265), 0.092975717364, 0.022120404542, 6.197183098592, 0.003362873872, 1.000542940181, 6.065792280089, 0.001906508366, 19, 0, 0.003362873872, 6.184438040346, -0.009382184373, 0.998485234632, 6.046606141692, -0.017279630031, 20, 1, -0.009382184373), ('str', 13, 0.036516853933, 4.775293712825, (4, '10100', 5, 0.02947845805), 0.120870106332, 0.028756924118, 6.197183098592, 0.003362873872, 1.000542940181, 6.067360847171, 0.003475075448, 19, 0, 0.003362873872, 6.198250728863, 0.004430504144, 1.00071531042, 6.05905587301, -0.004829898713, 20, 1, 0.004430504144), ('subscribed', 3, 0.008426966292, 6.890770930245, (43, '0010101', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('target', 3, 0.008426966292, 6.890770930245, (44, '0010110', 7, 0.009523809524), 0.040249874513, 0.009576086447, 6.191549295775, -0.002270928944, 0.99963335569, 6.060793864566, -0.003091907158, 19, 0, -0.002270928944, 6.175637393768, -0.018182830951, 0.997064359266, 6.044649361406, -0.019236410317, 19, 0, -0.018182830951), ('tmp', 4, 0.011235955056, 6.475733430966, (29, '011010', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083), ('warnings', 13, 0.036516853933, 4.775293712825, (5, '10101', 5, 0.02947845805), 0.120870106332, 0.028756924118, 6.197183098592, 0.003362873872, 1.000542940181, 6.067360847171, 0.003475075448, 19, 0, 0.003362873872, 6.198250728863, 0.004430504144, 1.00071531042, 6.05905587301, -0.004829898713, 20, 1, 0.004430504144), ('work', 4, 0.011235955056, 6.475733430966, (30, '011011', 6, 0.010884353741), 0.050434116514, 0.011999079885, 6.194366197183, 0.000545972464, 1.000088147935, 6.062174780046, -0.001710991677, 19, 0, 0.000545972464, 6.176136363636, -0.017683861083, 0.997144918573, 6.042903872357, -0.020981899366, 19, 0, -0.017683861083)], (45, (-0.012373361619, -0.017683861083, -0.018182830951, 0.040414009515), (0.000358179037, 0.000545972464, -0.002270928944, 0.003362873872)), ((0, 36, 3, 2, 4, 0), ([], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'subscribed', 'target', 'tmp', 'work'], ['REQUIRED', 'ok', 'sorted'], ['str', 'warnings'], ['append', 'errors', 'rel', 'root'], []), [('errors', 23, 3.952171474909, 0, 0.040414009515, 0.003362873872), ('append', 16, 4.475733430966, 1, 0.015003304693, 0.003362873872), ('rel', 16, 4.475733430966, 2, 0.015003304693, 0.003362873872), ('root', 15, 4.568842835358, 3, 0.011458367656, 0.003362873872), ('str', 13, 4.775293712825, 4, 0.004430504144, 0.003362873872), ('warnings', 13, 4.775293712825, 5, 0.004430504144, 0.003362873872), ('REQUIRED', 11, 5.016301812329, 6, -0.002515876893, 0.003362873872), ('ok', 9, 5.305808429524, 7, -0.009382184373, 0.003362873872), ('sorted', 9, 5.305808429524, 8, -0.009382184373, 0.003362873872), ('Path', 8, 5.475733430966, 9, -0.01278574196, 0.003362873872)], [('_', 3, 6.890770930245, 31, -0.018182830951, -0.002270928944), ('bool', 3, 6.890770930245, 32, -0.018182830951, -0.002270928944), ('documented', 3, 6.890770930245, 33, -0.018182830951, -0.002270928944), ('dst', 3, 6.890770930245, 34, -0.018182830951, -0.002270928944), ('findall', 3, 6.890770930245, 35, -0.018182830951, -0.002270928944), ('needle', 3, 6.890770930245, 36, -0.018182830951, -0.002270928944), ('published', 3, 6.890770930245, 37, -0.018182830951, -0.002270928944), ('read_text', 3, 6.890770930245, 38, -0.018182830951, -0.002270928944), ('replace', 3, 6.890770930245, 39, -0.018182830951, -0.002270928944), ('self_test', 3, 6.890770930245, 40, -0.018182830951, -0.002270928944)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-golomb inventory")
 if any("identifier-golomb" in t for t in md_texts): p.append("md identifier-golomb anchor divergence")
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
  self.assertTrue(problems(src,["identifier-golomb"]))
if __name__=="__main__": unittest.main()
