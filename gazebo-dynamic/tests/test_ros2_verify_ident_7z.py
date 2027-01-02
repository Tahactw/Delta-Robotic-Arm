import ast,collections,math,os,unittest
# Distinct case-sensitively; 7z-model item-sequence profile (signature 256 bits + metadata).
# Prefix/spectrum attribution labelled per issue method (container/table in full, token shares).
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
 Bzstd0,zs_h0,zs_p0,zs_s0,zs_c0,zs_lb0,zs_lq0,zs_llv0,zs_llf0,zs_lll0,zs_mlv0,zs_mlf0,zs_mll0,zs_ofv0,zs_off0,zs_ofl0,zs_ofc0,zs_ok0,zs_syms0,zs_tok0,zs_ring0,zs_lits0=zstd(x)
 def lz4(seq,W=256,Lmax=64,min_match=4,no_overlap=False,lazy=False,tie_largest=False,offset_width=16,lit_huffman=False,token_bits=8,header_excluded=False):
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
   llens=pm_lengths(lf,15)
   lit_charge_of={s:llens[i] for i,s in enumerate(syms)}
  else:
   wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
   lit_charge_of={s:wlit for s in syms}
  def ext_bytes(v):
   return 0 if v<15 else (v-15)//255+1
  header=0 if header_excluded else 64
  seq_charges=[]; payload=0
  split=[0,0,0,0]  # token, extension, offset, literal
  for sstart,lits,ML,OF in sequences:
   LL=len(lits)
   lit_charge=sum(lit_charge_of[sym] for pos,sym in lits)
   ext=8*(ext_bytes(LL)+(ext_bytes(ML-4) if ML>0 else 0))
   off=offset_width if ML>0 else 0
   seq_charges.append((lit_charge,token_bits,ext,off))
   split[0]+=token_bits; split[1]+=ext; split[2]+=off; split[3]+=lit_charge
   payload+=lit_charge+token_bits+ext+off
  out=[]
  for sstart,lits,ML,OF in sequences:
   for pos,sym in lits: out.append(sym)
   for _ in range(ML): out.append(out[-OF])
  ok=(out==seq)
  return (header+payload,header,payload,sequences,seq_charges,tuple(split),ok,syms,tokens,literals,lit_charge_of)
 Blz40,lz4_h0,lz4_p0,lz4_s0,lz4_c0,lz4_sp0,lz4_ok0,lz4_syms0,lz4_tok0,lz4_lits0,lz4_lc0=lz4(x)
 def snappy(seq,W=65536,Lmax=64,min_match=4,no_overlap=False,lazy=False,tie_largest=False,copy_mode=None,lit_huffman=False,preamble_excluded=False,tag_extended=False):
  seq=list(seq); n=len(seq)
  _,tokens,_ok=lz77(seq,W=W,Lmax=Lmax,min_match=min_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest)
  syms=sorted(set(seq)); Vseq=len(syms)
  elements=[]; pending=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": pending.append((start,val))
   else:
    if pending:
     elements.append(("lit",pending[0][0],pending,0)); pending=[]
    elements.append(("match",start,ell,val))
  if pending:
   elements.append(("lit",pending[0][0],pending,0))
  literals=[sym for kind,start,payload,OF in elements if kind=="lit" for pos,sym in payload]
  if lit_huffman:
   lf=[collections.Counter(literals).get(s,0) for s in syms]
   llens=pm_lengths(lf,15)
   lit_charge_of={s:llens[i] for i,s in enumerate(syms)}
  else:
   wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
   lit_charge_of={s:wlit for s in syms}
  preamble=0 if preamble_excluded else 8*max(1,math.ceil(n.bit_length()/7)) if n else 8
  charges=[]; payload_bits=0
  split=[0,0,0,0,0]  # lit-tag, lit-payload, copy1, copy2, copy4
  for kind,start,payload,OF in elements:
   if kind=="lit":
    LL=len(payload)
    if tag_extended: tag_bytes=2
    elif LL-1<60: tag_bytes=1
    else: tag_bytes=min(5,1+max(1,math.ceil((LL-1).bit_length()/8)))
    lit_charge=sum(lit_charge_of[sym] for pos,sym in payload)
    charge=8*tag_bytes+lit_charge
    split[0]+=8*tag_bytes; split[1]+=lit_charge
    charges.append((charge,8*tag_bytes,lit_charge))
   else:
    ML=payload
    if copy_mode==2: cls=2
    elif copy_mode==4: cls=4
    elif 4<=ML<=11 and OF<2048: cls=1
    elif OF<65536: cls=2
    else: cls=4
    charge=8*{1:2,2:3,4:5}[cls]
    split[1+cls if cls<4 else 4]+=charge
    charges.append((charge,cls,0))
   payload_bits+=charge
  out=[]
  for kind,start,payload,OF in elements:
   if kind=="lit":
    for pos,sym in payload: out.append(sym)
   else:
    for _ in range(payload): out.append(out[-OF])
  ok=(out==seq)
  return (preamble+payload_bits,preamble,payload_bits,elements,charges,tuple(split),ok,syms,tokens,literals,lit_charge_of)
 Bsnap0,snap_h0,snap_p0,snap_s0,snap_c0,snap_sp0,snap_ok0,snap_syms0,snap_tok0,snap_lits0,snap_lc0=snappy(x)
 def lzo(seq,W=65536,Lmax=64,min_match=3,no_overlap=False,lazy=False,tie_largest=False,copy_mode=None,lit_huffman=False,header_excluded=False,tag_extended=False):
  seq=list(seq); n=len(seq)
  _,tokens,_ok=lz77(seq,W=W,Lmax=Lmax,min_match=min_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest)
  syms=sorted(set(seq)); Vseq=len(syms)
  elements=[]; pending=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": pending.append((start,val))
   else:
    if pending:
     elements.append(("lit",pending[0][0],pending,0)); pending=[]
    elements.append(("match",start,ell,val))
  if pending:
   elements.append(("lit",pending[0][0],pending,0))
  literals=[sym for kind,start,payload,OF in elements if kind=="lit" for pos,sym in payload]
  if lit_huffman:
   lf=[collections.Counter(literals).get(s,0) for s in syms]
   llens=pm_lengths(lf,15)
   lit_charge_of={s:llens[i] for i,s in enumerate(syms)}
  else:
   wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
   lit_charge_of={s:wlit for s in syms}
  header=0 if header_excluded else 48
  charges=[]; payload_bits=0
  split=[0,0,0,0,0]  # lit-tag, lit-payload, short, medium, long
  for kind,start,payload,OF in elements:
   if kind=="lit":
    LL=len(payload)
    if tag_extended: tag_bytes=2
    elif LL<=18: tag_bytes=1
    else: tag_bytes=1+math.ceil((LL-18)/255)
    lit_charge=sum(lit_charge_of[sym] for pos,sym in payload)
    charge=8*tag_bytes+lit_charge
    split[0]+=8*tag_bytes; split[1]+=lit_charge
    charges.append((charge,8*tag_bytes,lit_charge))
   else:
    ML=payload
    if copy_mode=="medium": cls="medium"; charge=24
    elif copy_mode=="long": cls="long"; charge=24+8*max(1,math.ceil((ML-33)/255)) if ML>33 else 32
    elif ML<=8 and OF<=16384: cls="short"; charge=16
    elif ML<=33 and OF<=49151: cls="medium"; charge=24
    else: cls="long"; charge=24+8*math.ceil((ML-33)/255)
    split[{"short":2,"medium":3,"long":4}[cls]]+=charge
    charges.append((charge,cls,0))
   payload_bits+=charge
  out=[]
  for kind,start,payload,OF in elements:
   if kind=="lit":
    for pos,sym in payload: out.append(sym)
   else:
    for _ in range(payload): out.append(out[-OF])
  ok=(out==seq)
  return (header+payload_bits,header,payload_bits,elements,charges,tuple(split),ok,syms,tokens,literals,lit_charge_of)
 Blzo0,lzo_h0,lzo_p0,lzo_s0,lzo_c0,lzo_sp0,lzo_ok0,lzo_syms0,lzo_tok0,lzo_lits0,lzo_lc0=lzo(x)
 def lzma(seq,W=4096,Lmax=273,min_match=2,no_overlap=False,lazy=False,tie_largest=False,ring_size=4,lit_huffman=False,header_excluded=False):
  seq=list(seq); n=len(seq)
  _,tokens,_ok=lz77(seq,W=W,Lmax=Lmax,min_match=min_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest)
  syms=sorted(set(seq)); Vseq=len(syms)
  literals=[t[2] for t in tokens if t[1]=="lit"]
  if lit_huffman:
   lf=[collections.Counter(literals).get(s,0) for s in syms]
   llens=pm_lengths(lf,15)
   lit_charge_of={s:2+llens[i] for i,s in enumerate(syms)}
  else:
   wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
   lit_charge_of={s:2+wlit for s in syms}
  header=0 if header_excluded else 136
  charges=[]; payload_bits=0
  split=[0,0,0]  # literal, rep, explicit
  ring=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit":
    ch=lit_charge_of[val]; split[0]+=ch
    charges.append((ch,-1))
   else:
    ML,OF=ell,val
    lencode=math.ceil(math.log2(ML))
    if ring_size and OF in ring:
     rep_idx=ring.index(OF); ch=4+lencode; split[1]+=ch
    else:
     rep_idx=-1; ch=20+lencode; split[2]+=ch
    charges.append((ch,rep_idx))
    ring=[OF]+[r for r in ring if r!=OF]
    ring=ring[:ring_size] if ring_size else []
   payload_bits+=charges[-1][0]
  out=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": out.append(val)
   else:
    for _ in range(ell): out.append(out[-val])
  ok=(out==seq)
  return (header+payload_bits,header,payload_bits,tokens,charges,tuple(split),ok,syms,tokens,literals,lit_charge_of)
 Blzma0,lzma_h0,lzma_p0,lzma_s0,lzma_c0,lzma_sp0,lzma_ok0,lzma_syms0,lzma_tok0,lzma_lits0,lzma_lc0=lzma(x)
 def lzf(seq,W=8192,Lmax=262,min_match=3,no_overlap=False,lazy=False,tie_largest=False,run_cap=32,lit_huffman=False,header_bits=0,short_max=8):
  seq=list(seq); n=len(seq)
  _,tokens,_ok=lz77(seq,W=W,Lmax=Lmax,min_match=min_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest)
  syms=sorted(set(seq)); Vseq=len(syms)
  elements=[]; pending=[]
  def flush():
   while pending:
    chunk=pending[:run_cap]; del pending[:run_cap]
    elements.append(("lit",chunk[0][0],chunk,0))
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": pending.append((start,val))
   else:
    flush()
    elements.append(("match",start,ell,val))
  flush()
  literals=[sym for kind,start,payload,OF in elements if kind=="lit" for pos,sym in payload]
  if lit_huffman:
   lf=[collections.Counter(literals).get(s,0) for s in syms]
   llens=pm_lengths(lf,15)
   lit_charge_of={s:llens[i] for i,s in enumerate(syms)}
  else:
   wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
   lit_charge_of={s:wlit for s in syms}
  charges=[]; payload_bits=0
  split=[0,0,0,0]  # control, literal payload, short, long
  for kind,start,payload,OF in elements:
   if kind=="lit":
    lit_charge=sum(lit_charge_of[sym] for pos,sym in payload)
    charge=8+lit_charge
    split[0]+=8; split[1]+=lit_charge
    charges.append((charge,8,lit_charge))
   else:
    ML=payload
    if ML<=short_max: charge=16; split[2]+=16; cls="short"
    else: charge=24; split[3]+=24; cls="long"
    split[0]+=8
    charges.append((charge,cls,0))
   payload_bits+=charge
  out=[]
  for kind,start,payload,OF in elements:
   if kind=="lit":
    for pos,sym in payload: out.append(sym)
   else:
    for _ in range(payload): out.append(out[-OF])
  ok=(out==seq)
  return (header_bits+payload_bits,header_bits,payload_bits,elements,charges,tuple(split),ok,syms,tokens,literals,lit_charge_of)
 Blzf0,lzf_h0,lzf_p0,lzf_s0,lzf_c0,lzf_sp0,lzf_ok0,lzf_syms0,lzf_tok0,lzf_lits0,lzf_lc0=lzf(x)
 def lzjb(seq,W=1024,Lmax=10,min_match=3,no_overlap=False,lazy=False,tie_largest=False,block_size=8,lit_huffman=False,header_bits=0,match_bits=16):
  seq=list(seq); n=len(seq)
  _,tokens,_ok=lz77(seq,W=W,Lmax=Lmax,min_match=min_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest)
  syms=sorted(set(seq)); Vseq=len(syms)
  literals=[t[2] for t in tokens if t[1]=="lit"]
  if lit_huffman:
   lf=[collections.Counter(literals).get(s,0) for s in syms]
   llens=pm_lengths(lf,15)
   lit_charge_of={s:llens[i] for i,s in enumerate(syms)}
  else:
   wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
   lit_charge_of={s:wlit for s in syms}
  blocks=math.ceil(len(tokens)/block_size) if tokens else 0
  mask_bits=8*blocks
  charges=[]; payload_bits=mask_bits
  split=[mask_bits,0,0]  # mask, literal, match
  for idx,(start,kind,val,ell,charge) in enumerate(tokens):
   block_len=min(block_size,len(tokens)-block_size*(idx//block_size))
   mask_share=8/block_len
   if kind=="lit":
    ch=lit_charge_of[val]; split[1]+=ch
   else:
    ch=match_bits; split[2]+=ch
   charges.append((ch+mask_share,ch))
   payload_bits+=ch
  out=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": out.append(val)
   else:
    for _ in range(ell): out.append(out[-val])
  ok=(out==seq)
  return (header_bits+payload_bits,header_bits,payload_bits,tokens,charges,tuple(split),ok,syms,tokens,literals,lit_charge_of)
 Blzjb0,lzjb_h0,lzjb_p0,lzjb_s0,lzjb_c0,lzjb_sp0,lzjb_ok0,lzjb_syms0,lzjb_tok0,lzjb_lits0,lzjb_lc0=lzjb(x)
 Blzrw0,lzrw_h0,lzrw_p0,lzrw_s0,lzrw_c0,lzrw_sp0,lzrw_ok0,lzrw_syms0,lzrw_tok0,lzrw_lits0,lzrw_lc0=lzjb(x,W=4096,Lmax=18)
 def lznt1(seq,W=4096,chunk_size=4096,min_match=3,no_overlap=False,lazy=False,tie_largest=False,block_size=8,fixed_lb=None,lit_huffman=False,header_bits=16,match_bits=16):
  seq=list(seq); n=len(seq)
  def lb_of(pos):
   if fixed_lb is not None: return fixed_lb
   for lim,lb in ((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,6),(2048,5)):
    if pos<lim: return lb
   return 4
  tokens=[]
  for cs in range(0,n,chunk_size):
   ce=min(n,cs+chunk_size)
   def best(i):
    pos=i-cs; lb=lb_of(pos); disp=16-lb
    maxd=min(W,pos,2**disp)
    cap0=min(2**lb+2,ce-i)
    best_ell=0; best_d=0
    for d in range(1,maxd+1):
     cap=min(cap0,d) if no_overlap else cap0
     ell=0
     while ell<cap and seq[i+ell]==seq[i-d+ell]: ell+=1
     if ell>best_ell or (tie_largest and ell==best_ell and ell>0):
      best_ell=ell; best_d=d
    return best_ell,best_d
   i=cs
   while i<ce:
    ell,d=best(i)
    if lazy and ell>=min_match and i+1<ce:
     ell_next,_=best(i+1)
     if ell_next>ell:
      tokens.append((i,"lit",seq[i],1,0)); i+=1; continue
    if ell>=min_match:
     tokens.append((i,"match",d,ell,0)); i+=ell
    else:
     tokens.append((i,"lit",seq[i],1,0)); i+=1
  syms=sorted(set(seq)); Vseq=len(syms)
  literals=[t[2] for t in tokens if t[1]=="lit"]
  if lit_huffman:
   lf=[collections.Counter(literals).get(s,0) for s in syms]
   llens=pm_lengths(lf,15)
   lit_charge_of={s:llens[i] for i,s in enumerate(syms)}
  else:
   wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
   lit_charge_of={s:wlit for s in syms}
  chunks=math.ceil(n/chunk_size) if n else 0
  header_total=header_bits*chunks
  # per-chunk item index for block grouping
  chunk_items=collections.Counter(t[0]//chunk_size for t in tokens)
  mask_bits=sum(8*math.ceil(c/block_size) for c in chunk_items.values())
  charges=[]; payload_bits=header_total+mask_bits
  split=[header_total,mask_bits,0,0]
  seen_in_chunk=collections.Counter()
  for (start,kind,val,ell,charge) in tokens:
   ci=start//chunk_size; idx=seen_in_chunk[ci]; seen_in_chunk[ci]+=1
   block_len=min(block_size,chunk_items[ci]-block_size*(idx//block_size))
   mask_share=8/block_len
   header_share=header_bits/chunk_items[ci] if chunk_items[ci] else 0.0
   ch=lit_charge_of[val] if kind=="lit" else match_bits
   split[2 if kind=="lit" else 3]+=ch
   charges.append((ch+mask_share+header_share,ch))
   payload_bits+=ch
  out=[]
  for start,kind,val,ell,charge in tokens:
   if kind=="lit": out.append(val)
   else:
    for _ in range(ell): out.append(out[-val])
  ok=(out==seq)
  return (payload_bits,header_total,payload_bits-header_total,tokens,charges,tuple(split),ok,syms,tokens,literals,lit_charge_of)
 Blznt10,lznt1_h0,lznt1_p0,lznt1_s0,lznt1_c0,lznt1_sp0,lznt1_ok0,lznt1_syms0,lznt1_tok0,lznt1_lits0,lznt1_lc0=lznt1(x)
 def huff_lengths(freq_map):
  syms=sorted(freq_map)
  if not syms: return {}
  if len(syms)==1: return {syms[0]:1}
  import heapq
  heap=[]; seq_ctr=[0]
  for sym in syms:
   heapq.heappush(heap,(freq_map[sym],sym,seq_ctr[0],[sym])); seq_ctr[0]+=1
  lengths={sym:0 for sym in syms}
  while len(heap)>1:
   w1,k1,_,g1=heapq.heappop(heap); w2,k2,_,g2=heapq.heappop(heap)
   for sym in g1+g2: lengths[sym]+=1
   heapq.heappush(heap,(w1+w2,min(k1,k2),seq_ctr[0],g1+g2)); seq_ctr[0]+=1
  return lengths
 def lzx(seq,W=32768,block_size=32768,min_match=2,max_match=257,no_overlap=False,lazy=False,tie_largest=False,no_ring=False,fixed_lit=False,header_excluded=False,extra_plus1=False):
  seq=list(seq); n=len(seq)
  syms=sorted(set(seq)); Vseq=len(syms); sym_index={s:i for i,s in enumerate(syms)}
  tokens=[]  # (start,kind,val,ell,(slot,lh,extra))
  for bs in range(0,n,block_size):
   be=min(n,bs+block_size)
   def best(i):
    maxd=min(W,i-bs); cap0=min(max_match,be-i)
    best_ell=0; best_d=0
    for d in range(1,maxd+1):
     cap=min(cap0,d) if no_overlap else cap0
     ell=0
     while ell<cap and seq[i+ell]==seq[i-d+ell]: ell+=1
     if ell>best_ell or (tie_largest and ell==best_ell and ell>0):
      best_ell=ell; best_d=d
    return best_ell,best_d
   R=[1,1,1]; i=bs
   while i<be:
    ell,d=best(i)
    if lazy and ell>=min_match and i+1<be:
     ell_next,_=best(i+1)
     if ell_next>ell:
      tokens.append((i,"lit",seq[i],1,(-1,-1,0))); i+=1; continue
    if ell>=min_match:
     OF=d; lh=min(ell-2,7)
     if not no_ring and OF==R[0]: slot=0; extra=0
     elif not no_ring and OF==R[1]:
      slot=1; extra=0; R=[R[1],R[0],R[2]]
     elif not no_ring and OF==R[2]:
      slot=2; extra=0; R=[R[2],R[0],R[1]]
     else:
      if OF==1: slot=3; extra=0
      else:
       e=math.floor(math.log2(OF-1))+1; slot=3+e; extra=e
      R=[OF,R[0],R[1]]
     if extra_plus1 and slot>=3: extra+=1
     tokens.append((i,"match",OF,ell,(slot,lh,extra))); i+=ell
    else:
     tokens.append((i,"lit",seq[i],1,(-1,-1,0))); i+=1
  literals=[t[2] for t in tokens if t[1]=="lit"]
  wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else 1
  lit_charge_of={s:wlit for s in syms}
  blocks=math.ceil(n/block_size) if n else 0
  header_total=0; main_bits=0; length_bits=0; extra_bits=0
  charges=[None]*len(tokens)
  for bi in range(blocks):
   idxs=[j for j,t in enumerate(tokens) if t[0]//block_size==bi]
   main_freq=collections.Counter(); len_freq=collections.Counter()
   for j in idxs:
    start,kind,val,ell,(slot,lh,extra)=tokens[j]
    if kind=="lit":
     if not fixed_lit: main_freq[sym_index[val]]+=1
    else:
     main_freq[Vseq+slot*8+lh]+=1
     if ell-2>=8: len_freq[ell-10]+=1
   main_len=huff_lengths(main_freq); len_len=huff_lengths(len_freq)
   header=0 if header_excluded else 24+4*len(main_freq)+4*len(len_freq)
   header_total+=header
   for j in idxs:
    start,kind,val,ell,(slot,lh,extra)=tokens[j]
    if kind=="lit":
     ch=wlit if fixed_lit else main_len[sym_index[val]]
     main_bits+=ch; raw=ch
    else:
     ch=main_len[Vseq+slot*8+lh]; main_bits+=ch; raw=ch
     if ell-2>=8:
      lc=len_len[ell-10]; length_bits+=lc; raw+=lc
     extra_bits+=extra; raw+=extra
    charges[j]=(raw+header/len(idxs),raw)
  total=header_total+main_bits+length_bits+extra_bits
  out=[]
  for start,kind,val,ell,meta in tokens:
   if kind=="lit": out.append(val)
   else:
    for _ in range(ell): out.append(out[-val])
  ok=(out==seq)
  return (total,header_total,total-header_total,tokens,charges,(header_total,main_bits,length_bits,extra_bits),ok,syms,tokens,literals,lit_charge_of)
 Blzx0,lzx_h0,lzx_p0,lzx_s0,lzx_c0,lzx_sp0,lzx_ok0,lzx_syms0,lzx_tok0,lzx_lits0,lzx_lc0=lzx(x)
 def bzip2(seq,block_size=4096,no_bwt=False,no_mtf=False,no_rle=False,sentinel_first=False,group_size=50,header_excluded=False,fixed_width=False):
  seq=list(seq); n=len(seq)
  tokens=[]; charges=[]; split=[0,0,0,0]
  syms_all=sorted(set(seq)); wlit=max(1,math.ceil(math.log2(len(syms_all)))) if len(syms_all)>1 else 1
  lit_charge_of={s:wlit for s in syms_all}
  ok_all=True; mtf_all=[]; runs_all=[]; block_profiles=[]
  for bs in range(0,n,block_size):
   block=seq[bs:bs+block_size]
   distinct=sorted(set(block))
   alpha=([SENT]+distinct) if sentinel_first else (distinct+[SENT])
   A=len(alpha); alpha_index={s:i for i,s in enumerate(alpha)}
   if no_bwt:
    L=block+[SENT]; primary=0
   else:
    L,primary,_,_,_=bwt(block,sentinel_first=sentinel_first,mtf_init=alpha)
   if no_mtf:
    coded=[(alpha_index[sym],"bwt",1) for sym in L]
    eob=A; alpha_size=A+1
    mtf_idx=[]
   else:
    lst=list(alpha); mtf_idx=[]
    for sym in L:
     j=lst.index(sym); mtf_idx.append(j); lst.pop(j); lst.insert(0,sym)
    coded=[]; i=0
    while i<len(mtf_idx):
     if mtf_idx[i]==0 and not no_rle:
      j=i
      while j<len(mtf_idx) and mtf_idx[j]==0: j+=1
      run_len=j-i; runs_all.append(run_len)
      v=run_len+1; digits=[]
      while v>1:
       digits.append(v&1); v>>=1
      for pos,d in enumerate(digits):
       coded.append((d,"runa" if d==0 else "runb",(d+1)*(2**pos)))
      i=j
     elif mtf_idx[i]==0 and no_rle:
      coded.append((2,"zero",1)); i+=1
     else:
      coded.append((mtf_idx[i]+(2 if no_rle else 1),"nonzero",1)); i+=1
    eob=A+1+(1 if no_rle else 0); alpha_size=A+2+(1 if no_rle else 0)
   coded.append((eob,"eob",1))
   mtf_all.extend(mtf_idx)
   freq_map=collections.Counter(c[0] for c in coded)
   if fixed_width:
    fw=max(1,math.ceil(math.log2(alpha_size))) if alpha_size>1 else 1
    lengths={sym:fw for sym in range(alpha_size)}
   else:
    freqs=[freq_map.get(sym,0) for sym in range(alpha_size)]
    lens=pm_lengths(freqs,20)
    lengths={sym:lens[sym] for sym in range(alpha_size)}
    if len(freq_map)==1:
     lengths={sym:(1 if sym in freq_map else 0) for sym in range(alpha_size)}
   groups=math.ceil(len(coded)/group_size)
   header=0 if header_excluded else 48+16+16*math.ceil(A/16)
   selector=0 if header_excluded else 3+15+groups
   table=0
   if not header_excluded:
    prev=lengths[0]; table=5
    for sym in range(alpha_size):
     table+=1+2*abs(lengths[sym]-prev); prev=lengths[sym]
   coded_bits=sum(lengths[c[0]] for c in coded)
   split[0]+=header; split[1]+=selector; split[2]+=table; split[3]+=coded_bits
   overhead=header+selector+table
   start_pos=bs
   for sym,kind,cover in coded:
    tokens.append((start_pos,kind,sym,cover,(bs//block_size,)))
    charges.append((lengths[sym]+overhead/len(coded),lengths[sym]))
    start_pos+=cover
   block_profiles.append((bs//block_size,len(block),A,primary,len(coded),groups,overhead+coded_bits))
   # decode check
   if no_mtf:
    L2=[alpha[c[0]] for c in coded[:-1]]
    mtf2=None
   else:
    mtf2=[]; i=0
    while i<len(coded)-1:
     sym,kind,cover=coded[i]
     if kind in ("runa","runb"):
      total=0; pos=0
      while i<len(coded)-1 and coded[i][1] in ("runa","runb"):
       total+=(coded[i][0]+1)*(2**pos); pos+=1; i+=1
      mtf2.extend([0]*total)
     elif kind=="zero":
      mtf2.append(0); i+=1
     else:
      mtf2.append(sym-(2 if no_rle else 1)); i+=1
    lst=list(alpha); L2=[]
    for j in mtf2:
     sym=lst[j]; L2.append(sym); lst.pop(j); lst.insert(0,sym)
   if no_bwt:
    block2=[s for s in L2 if s!=SENT]
   else:
    # inverse BWT via LF mapping
    counts=collections.Counter(L2); starts={}; acc=0
    for sym in alpha:
     starts[sym]=acc; acc+=counts.get(sym,0)
    occ=collections.Counter(); lf=[]
    for sym in L2:
     lf.append(starts[sym]+occ[sym]); occ[sym]+=1
    out=[]; idx=primary
    for _ in range(len(L2)):
     idx=lf[idx]; out.append(L2[idx])
    block2=[s for s in out if s!=SENT]
   if block2!=block: ok_all=False
  total=sum(split)
  literals=[]
  return (total,split[0]+split[1]+split[2],split[3],tokens,charges,tuple(split),ok_all,syms_all,tokens,literals,lit_charge_of,mtf_all,runs_all,block_profiles)
 _bz=bzip2(x)
 Bbzip20=_bz[0]
 def xz(seq,chunk_size=4096,W=4096,min_match=2,max_match=273,no_overlap=False,lazy=False,tie_largest=False,no_ring=False,dict_reset_each=False,no_props_reset=False,uncompressed_only=False,lzma_only=False,container_excluded=False,no_index_footer_check=False,header_excluded=False,lit_no_plus2=False,ring_init=None):
  seq=list(seq); n=len(seq)
  syms=sorted(set(seq)); Vseq=len(syms)
  wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else (1 if Vseq==1 else 0)
  lit_charge_of={s:wlit for s in syms}
  tokens=[]; charges=[]
  chunk_headers=0; chunk_payloads=0; profiles=[]
  n_lzma_chunks=0; n_unc_chunks=0
  for ci,cs in enumerate(range(0,n,chunk_size)):
   ce=min(n,cs+chunk_size); positions=ce-cs
   def best(i):
    maxd=min(W,i-cs); cap0=min(max_match,ce-i)
    best_ell=0; best_d=0
    for d in range(1,maxd+1):
     cap=min(cap0,d) if no_overlap else cap0
     ell=0
     while ell<cap and seq[i+ell]==seq[i-d+ell]: ell+=1
     if ell>best_ell or (tie_largest and ell==best_ell and ell>0):
      best_ell=ell; best_d=d
    return best_ell,best_d
   ring=list(ring_init) if ring_init else []; ctoks=[]; i=cs
   while i<ce:
    ell,d=best(i)
    if lazy and ell>=min_match and i+1<ce:
     ell_next,_=best(i+1)
     if ell_next>ell:
      ctoks.append((i,"lit",seq[i],1,(ci,-1))); i+=1; continue
    if ell>=min_match:
     slot=ring.index(d) if (not no_ring and d in ring) else -1
     ctoks.append((i,"rep" if slot>=0 else "explicit",d,ell,(ci,slot)))
     if d in ring: ring.remove(d)
     ring.insert(0,d); ring=ring[:4]
     i+=ell
    else:
     ctoks.append((i,"lit",seq[i],1,(ci,-1))); i+=1
   def tok_charge(t):
    start,kind,val,ell,meta=t
    if kind=="lit": return wlit if lit_no_plus2 else 2+wlit
    if kind=="rep": return 4+math.ceil(math.log2(ell)) if ell>1 else 4
    return 20+(math.ceil(math.log2(ell)) if ell>1 else 0)
   lzma_payload=sum(tok_charge(t) for t in ctoks)+32
   props=0 if (no_props_reset and ci>0) else 8
   lzma_header=8+16+16+props
   unc_header=8+16; unc_payload=positions*wlit
   if uncompressed_only: choice="uncompressed"
   elif lzma_only: choice="lzma"
   else: choice="lzma" if lzma_header+lzma_payload<=unc_header+unc_payload else "uncompressed"
   reset_class="dict+state+props" if ci==0 or dict_reset_each else "state+props"
   if choice=="lzma":
    n_lzma_chunks+=1; header=lzma_header; payload=lzma_payload
    chunk_headers+=header; chunk_payloads+=payload
    for t in ctoks:
     tokens.append(t); charges.append((tok_charge(t)+(header+32)/len(ctoks),tok_charge(t)))
    profiles.append((ci,positions,choice,reset_class,len(ctoks),header,payload,(unc_header+unc_payload)-(header+payload)))
   else:
    n_unc_chunks+=1; header=unc_header; payload=unc_payload
    chunk_headers+=header; chunk_payloads+=payload
    for j in range(cs,ce):
     tokens.append((j,"lit",seq[j],1,(ci,-1))); charges.append((wlit+header/positions,wlit))
    profiles.append((ci,positions,choice,reset_class,positions,header,payload,(lzma_header+lzma_payload)-(header+payload)))
  end_control=8
  if container_excluded:
   total=chunk_headers+chunk_payloads+end_control
   split=(0,0,chunk_headers,chunk_payloads,end_control,0,0,0,0,0)
  else:
   stream_header=0 if header_excluded else 96
   block_header=0 if header_excluded else 64
   block_payload=block_header+chunk_headers+chunk_payloads+end_control
   padding=(32-block_payload%32)%32
   check=0 if no_index_footer_check else 64
   unpadded_bytes=math.ceil((block_header+chunk_headers+chunk_payloads+end_control+check)/8)
   def varint_bits(v):
    return 8*math.ceil(max(1,v.bit_length())/7)
   index_body=8+varint_bits(1)+varint_bits(unpadded_bytes)+varint_bits(n)
   index_pad=(32-index_body%32)%32
   index=0 if no_index_footer_check else index_body+index_pad+32
   stream_footer=0 if no_index_footer_check else 96
   total=stream_header+block_header+chunk_headers+chunk_payloads+end_control+padding+check+index+stream_footer
   split=(stream_header,block_header,chunk_headers,chunk_payloads,end_control,padding,check,index,stream_footer,total-chunk_payloads)
  out=[]
  for start,kind,val,ell,meta in tokens:
   if kind=="lit": out.append(val)
   else:
    for _ in range(ell): out.append(out[-val])
  ok=(out==seq)
  literals=[t[2] for t in tokens if t[1]=="lit"]
  return (total,total-chunk_payloads,chunk_payloads,tokens,charges,split,ok,syms,tokens,literals,lit_charge_of,profiles,(n_lzma_chunks,n_unc_chunks))
 _xz=xz(x); Bxz0=_xz[0]
 LEN_BASE=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258]
 LEN_EXTRA=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0]
 DIST_BASE=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577]
 DIST_EXTRA=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13]
 def gzip_model(seq,W=32768,min_match=3,max_match=258,no_overlap=False,lazy=False,tie_largest=False,fixed_huffman=False,stored=False,static_only=False,container_excluded=False,header_excluded=False,trailer_excluded=False,table_excluded=False,multi_member=False,fname_variant=False,stem="target",header_bits=80,trailer_bits=64,fdict=False,flevel=2,cinfo=None,header_delta=0,trailer_delta=0):
  seq=list(seq); n=len(seq)
  if cinfo is not None: W=min(W,256*(2**cinfo))
  if multi_member and n>4096:
   parts=[gzip_model(seq[i:i+4096],W=W,min_match=min_match,max_match=max_match,no_overlap=no_overlap,lazy=lazy,tie_largest=tie_largest,header_bits=header_bits,trailer_bits=trailer_bits) for i in range(0,n,4096)]
   total=sum(p[0] for p in parts); payload=sum(p[2] for p in parts)
   tokens=[]; charges=[]; off=0
   for p in parts:
    for t,ch in zip(p[3],p[4]):
     tokens.append((t[0]+off,t[1],t[2],t[3],t[4])); charges.append(ch)
    off+=4096
   split=tuple(sum(p[5][i] for p in parts) for i in range(10))
   return (total,total-payload,payload,tokens,charges,split,all(p[6] for p in parts),sorted(set(seq)),tokens,[t[2] for t in tokens if t[1]=="lit"],{},parts,None)
  syms=sorted(set(seq)); Vseq=len(syms); sym_index={s:i for i,s in enumerate(syms)}
  wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else (1 if Vseq==1 else 0)
  lit_charge_of={s:wlit for s in syms}
  tokens=[]
  if static_only or stored:
   tokens=[(i,"lit",seq[i],1,(0,-1,-1)) for i in range(n)]
  else:
   def best(i):
    maxd=min(W,i); cap0=min(max_match,n-i)
    best_ell=0; best_d=0
    for d in range(1,maxd+1):
     cap=min(cap0,d) if no_overlap else cap0
     ell=0
     while ell<cap and seq[i+ell]==seq[i-d+ell]: ell+=1
     if ell>best_ell or (tie_largest and ell==best_ell and ell>0):
      best_ell=ell; best_d=d
    return best_ell,best_d
   i=0
   while i<n:
    ell,d=best(i)
    if lazy and ell>=min_match and i+1<n:
     ell_next,_=best(i+1)
     if ell_next>ell:
      tokens.append((i,"lit",seq[i],1,(0,-1,-1))); i+=1; continue
    if ell>=min_match:
     ml=min(ell,258) if max_match<=258 else ell
     # length symbol for ml (cap at 258 for symbol table; extra ML beyond labelled in token)
     ls=285; lextra=0
     for k in range(29):
      hi=LEN_BASE[k]+(2**LEN_EXTRA[k]-1)
      if LEN_BASE[k]<=min(ml,258)<=hi:
       ls=257+k; lextra=LEN_EXTRA[k]; break
     ds=29; dextra=13
     for k in range(30):
      hi=DIST_BASE[k]+(2**DIST_EXTRA[k]-1)
      if DIST_BASE[k]<=d<=hi:
       ds=k; dextra=DIST_EXTRA[k]; break
     tokens.append((i,"match",d,ell,(0,ls,ds,lextra,dextra))); i+=ell
    else:
     tokens.append((i,"lit",seq[i],1,(0,-1,-1))); i+=1
  header=0 if (header_excluded or container_excluded) else header_bits+(8*(len(stem)+1)+72+16 if fname_variant else 0)+(32 if fdict else 0)+header_delta
  trailer=0 if (trailer_excluded or container_excluded) else trailer_bits+trailer_delta
  if stored:
   block_header=3; table=0
   payload_bits=n*wlit; eob_bits=0
   padding=(-(block_header+32))%8
   total=header+block_header+padding+32+payload_bits+trailer
   split=(header,block_header,table,payload_bits,eob_bits,padding,trailer,0,0,total-payload_bits)
   charges=[(wlit+(total-payload_bits)/n if n else wlit,wlit) for _ in tokens]
   return (total,total-payload_bits,payload_bits,tokens,charges,split,True,syms,tokens,[t[2] for t in tokens],lit_charge_of,[],None)
  ll_freq=[0]*286; dist_freq=[0]*30
  for start,kind,val,ell,meta in tokens:
   if kind=="lit": ll_freq[sym_index[val]]+=1
   else:
    ll_freq[meta[1]]+=1; dist_freq[meta[2]]+=1
  ll_freq[256]+=1
  if fixed_huffman:
   ll_len=[8]*144+[9]*112+[7]*24+[8]*8
   dist_len=[5]*30
   block_header=3; table=0; rle=[]
  else:
   ll_len=pm_lengths(ll_freq,15)
   if sum(1 for f in ll_freq if f)>0 and sum(1 for f in ll_freq if f)==1:
    ll_len=[1 if f else 0 for f in ll_freq]
   if any(dist_freq):
    dist_len=pm_lengths(dist_freq,15)
    if sum(1 for f in dist_freq if f)==1:
     dist_len=[1 if f else 0 for f in dist_freq]
   else:
    dist_len=[0]*30
   block_header=3+5+5+4+19*3
   lengths=ll_len+dist_len
   rle=[]; i=0
   while i<len(lengths):
    v=lengths[i]; j=i
    while j<len(lengths) and lengths[j]==v: j+=1
    run=j-i
    if v==0:
     while run>=11:
      take=min(run,138); rle.append((18,7)); run-=take
     if run>=3:
      rle.append((17,3)); run=0
     while run>0:
      rle.append((0,0)); run-=1
    else:
     rle.append((v,0)); run-=1
     while run>=3:
      take=min(run,6); rle.append((16,2)); run-=take
     while run>0:
      rle.append((v,0)); run-=1
    i=j
   cl_freq=[0]*19
   for sym,extra in rle: cl_freq[sym]+=1
   cl_len=pm_lengths(cl_freq,7)
   if sum(1 for f in cl_freq if f)==1:
    cl_len=[1 if f else 0 for f in cl_freq]
   table=0 if table_excluded else sum(cl_len[sym]+extra for sym,extra in rle)
  charges=[]; token_bits=0
  for start,kind,val,ell,meta in tokens:
   if kind=="lit":
    ch=ll_len[sym_index[val]]
   else:
    ch=ll_len[meta[1]]+meta[3]+dist_len[meta[2]]+meta[4]
   token_bits+=ch; charges.append(ch)
  eob_bits=ll_len[256]
  padding=(-(block_header+table+token_bits+eob_bits))%8
  total=header+block_header+table+token_bits+eob_bits+padding+trailer
  split=(header,block_header,table,token_bits,eob_bits,padding,trailer,len(rle),sum(1 for f in ll_freq if f),total-token_bits-eob_bits)
  overhead=total-token_bits-eob_bits
  charges=[(ch+overhead/len(tokens) if tokens else ch,ch) for ch in charges]
  out=[]
  for start,kind,val,ell,meta in tokens:
   if kind=="lit": out.append(val)
   else:
    for _ in range(ell): out.append(out[-val])
  ok=(out==seq)
  literals=[t[2] for t in tokens if t[1]=="lit"]
  return (total,overhead,token_bits+eob_bits,tokens,charges,split,ok,syms,tokens,literals,lit_charge_of,rle,(ll_len,dist_len))
 def zlib_model(seq,**kw):
  kw.setdefault("header_bits",16); kw.setdefault("trailer_bits",32)
  return gzip_model(seq,**kw)
 def zip_model(seq,**kw):
  kw.setdefault("header_bits",328); kw.setdefault("trailer_bits",632)
  return gzip_model(seq,**kw)
 def sevenz_model(seq,signature_excluded=False,metadata_excluded=False,name_excluded=False,short_name=False,timestamps=False,container_only=False,coder="lzma2",solid=False,non_solid=False,encoded_header=False,**kw):
  kw.setdefault("chunk_size",4096); kw.setdefault("W",4096); kw.setdefault("ring_init",[1,1,1,1])
  out=xz(seq,**kw)
  # xz split: (stream,block,chunk_headers,chunk_payloads,end,pad,check,index,footer,overhead)
  chunk_headers=out[5][2]; chunk_payloads=out[5][3]; end_control=out[5][4]
  n=len(list(seq))
  syms=sorted(set(seq)); Vseq=len(syms)
  wlit=max(1,math.ceil(math.log2(Vseq))) if Vseq>1 else (1 if Vseq==1 else 0)
  padding=(-chunk_payloads)%8
  packed=chunk_headers+chunk_payloads+padding+end_control
  def u64(v):
   if v<0x80: return 1
   if v<0x4000: return 2
   if v<0x200000: return 3
   if v<0x10000000: return 4
   return min(9,5+math.ceil((v.bit_length()-28)/8))
  packed_bytes=math.ceil(packed/8)
  metadata_bytes=(1+1+(1+1+1+1+u64(packed_bytes)+1+1+4+1)
   +(1+1+1+1+1+1+1+1+1+1+u64(n)+1+1+4+1)+1+(1+1+1+1+1+24+1)+1)
  if coder=="lzma1":
   packed=chunk_payloads+padding+32
   metadata_bytes+=6
  elif coder=="copy":
   packed=math.ceil(n*wlit/8)*8
   metadata_bytes-=2
  elif coder=="bcj":
   metadata_bytes+=8
  if name_excluded: metadata_bytes-=28
  if short_name: metadata_bytes-=20
  if timestamps: metadata_bytes+=40
  metadata=0 if metadata_excluded else 8*metadata_bytes
  signature=0 if signature_excluded else 256
  if encoded_header: metadata=metadata+8*metadata_bytes
  total=packed if container_only else signature+packed+metadata
  payload=chunk_payloads
  split=(signature,metadata,chunk_headers,chunk_payloads,end_control,padding,packed,metadata_bytes,packed_bytes,total-payload)
  return (total,total-payload,payload,out[3],out[4],split,out[6],out[7],out[8],out[9],out[10],out[11],out[12])
 Bgzip0=gzip_model(x)[0]
 Bzlib0=zlib_model(x)[0]
 Bzip0=zip_model(x)[0]
 _gz=sevenz_model(x)
 Blz0,def_header,def_payload,zs_seqs,zs_charges,lz4_split,lzdec_ok,def_syms,lz_tokens,zs_literals,lz4_lit_charge=_gz[:11]
 gz_rle=_gz[11]; gz_lens=_gz[12]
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
 for (start,kind,val,ell,charge),(ch,raw) in zip(zs_seqs,zs_charges):
  if kind=="lit": alloc[start]=ch
  else:
   for j in range(start,min(start+ell,N)): alloc[j]=ch/ell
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
 _lo=sevenz_model(x,container_only=True)
 lit_only=_lo[0]
 stored=8+8*N
 blocks=math.ceil(len(zs_seqs)/8) if zs_seqs else 0
 full_blocks=len(zs_seqs)//8
 partial=1 if len(zs_seqs)%8 else 0
 matches=[t for t in zs_seqs if t[1] in ("rep","explicit")]
 rep_slots=[sum(1 for t in matches if t[4][1]==k) for k in range(4)]
 chunks=len(gz_rle)
 chunk_profile=gz_rle
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  def_header,def_payload,def_header/Blz0 if Blz0 else 0.0,
  def_payload/Blz0 if Blz0 else 0.0,def_payload/N if N else 0.0,
  lz4_split[0],lz4_split[1],lz4_split[2],lz4_split[3],lz4_split[4],lz4_split[5],lz4_split[6],lz4_split[7],lz4_split[8],lz4_split[9],
  lz4_split[0]/Blz0 if Blz0 else 0.0,lz4_split[1]/Blz0 if Blz0 else 0.0,
  lz4_split[2]/Blz0 if Blz0 else 0.0,lz4_split[3]/Blz0 if Blz0 else 0.0,
  lz4_split[4]/Blz0 if Blz0 else 0.0,lz4_split[5]/Blz0 if Blz0 else 0.0,
  lz4_split[6]/Blz0 if Blz0 else 0.0,lz4_split[7]/Blz0 if Blz0 else 0.0,
  lz4_split[8]/Blz0 if Blz0 else 0.0,lz4_split[9]/Blz0 if Blz0 else 0.0,
  len(zs_seqs),len(lits),len(matches),blocks,full_blocks,partial,
  len(zs_literals),covered_match,
  chunks,gz_lens[0],gz_lens[1],len(zs_seqs),sum(1 for t in zs_seqs if t[1]=='lit'),sum(1 for t in zs_seqs if t[1]=='rep'),sum(1 for t in zs_seqs if t[1]=='explicit'),rep_slots[0],rep_slots[1],rep_slots[2],rep_slots[3],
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
  Blzss0/N if N else 0.0,Bdef0/N if N else 0.0,Bbrot0/N if N else 0.0,
  Bzstd0/N if N else 0.0,Blz40/N if N else 0.0,Bsnap0/N if N else 0.0,
  Blzo0/N if N else 0.0,Blzma0/N if N else 0.0,Blzf0/N if N else 0.0,Blzjb0/N if N else 0.0,Blzrw0/N if N else 0.0,Blznt10/N if N else 0.0,Blzx0/N if N else 0.0,Bbzip20/N if N else 0.0,Bxz0/N if N else 0.0,Bgzip0/N if N else 0.0,Bzlib0/N if N else 0.0,Bzip0/N if N else 0.0))
 totals=(Bzip0,Bzlib0,Bgzip0,Bxz0,Bbzip20,Blzx0,Blznt10,Blzrw0,Blzjb0,Blzf0,Blzma0,Blzo0,Bsnap0,Blz40,Bzstd0,Bbrot0,Bdef0,Blzss0,Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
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
 dist=(dist_counts([t[3] for t in matches]),dist_counts([t[2] for t in matches]),
  stats([t[3] for t in matches]),stats([t[2] for t in matches]),
  top_lit(),top_lit(False),lzdec_ok,tuple(chunk_profile),
  dist_counts([ch[1] for ch in zs_charges]))
 cum=0; tok_rows=[]
 for idx,((start,kind,val,ell,meta),(ch,raw)) in enumerate(zip(zs_seqs,zs_charges)):
  cum+=ch
  tok_rows.append((idx+1,meta[0],kind,ell,val,meta[1],r12(ch),r12(cum)))
 cw_top=tok_rows[:10]; cw_bot=tok_rows[-10:]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  inside=[(t,ch) for t,ch in zip(zs_seqs,zs_charges) if t[0]+t[3]<=k]
  payk=sum(ch[0] for t,ch in inside)
  row=[k,len(inside),payk,payk/k if k else 0.0,(def_header+payk)/k if k else 0.0]
  row+=[payk/k-prev,(payk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=payk/k
 merges=pref
 def var_row(seq,**kw):
  out=sevenz_model(seq,**kw)
  B2,header,payload,toks=out[0],out[1],out[2],out[3]
  ok2=out[6]
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,header,payload,len(toks),
   sum(1 for t in toks if t[1]=="lit"),sum(1 for t in toks if t[1] in ("rep","explicit")),
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,W=64),var_row(x,W=1024),var_row(x,W=32768),var_row(x,W=65536),
  var_row(x,chunk_size=1024),var_row(x,chunk_size=16384),var_row(x,chunk_size=65536),
  var_row(x,min_match=3),var_row(x,min_match=4),
  var_row(x,max_match=16),var_row(x,max_match=64),var_row(x,max_match=258),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),var_row(x,no_ring=True),
  var_row(x,coder="lzma1"),var_row(x,coder="copy"),var_row(x,coder="bcj"),
  var_row(x,solid=True),var_row(x,non_solid=True),var_row(x,encoded_header=True),
  var_row(x,signature_excluded=True),var_row(x,metadata_excluded=True),
  var_row(x,name_excluded=True),var_row(x,short_name=True),
  var_row(x,timestamps=True),var_row(x,container_only=True),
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
  out=sevenz_model(seq2); B2=out[0]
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
 ent_comps=[(Bzip0/N)*math.log(2),(Bzlib0/N)*math.log(2),(Bgzip0/N)*math.log(2),(Bxz0/N)*math.log(2),(Bbzip20/N)*math.log(2),(Blzx0/N)*math.log(2),(Blznt10/N)*math.log(2),(Blzrw0/N)*math.log(2),(Blzjb0/N)*math.log(2),(Blzf0/N)*math.log(2),(Blzma0/N)*math.log(2),(Blzo0/N)*math.log(2),(Bsnap0/N)*math.log(2),(Blz40/N)*math.log(2),(Bzstd0/N)*math.log(2),(Bbrot0/N)*math.log(2),(Bdef0/N)*math.log(2),(Blzss0/N)*math.log(2),(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=sevenz_model(seq2); B2=out[0]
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 3312, 9.303370786517, 3.239485014794, 1.534225929832, 0.651794485125, 1153.256665266521, 820, 2492, 0.247584541063, 0.752415458937, 7.0, 256, 528, 24, 2492, 8, 4, 2528, 66, 316, 820, 0.07729468599, 0.159420289855, 0.007246376812, 0.752415458937, 0.002415458937, 0.001207729469, 0.763285024155, 0.019927536232, 0.095410628019, 0.247584541063, 356, 356, 0, 45, 44, 1, 356, 0, 1, 0, 1, 356, 356, 0, 0, 0, 0, 0, 0, 2492, -820, 2528, -784, 2856, -456, 2848, -464, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14, 6.134831460674, 269, 6.095505617978, 2158, 6.193820224719, 19, 6.112359550562, 7.738764044944, 7.938202247191, 8.696629213483, 7.72191011236, 6.983146067416, 6.935393258427, 6.983146067416, 7.676966292135, 12.154494382022, 7.640449438202, 7.247191011236, 7.112359550562, 7.314606741573, 9.044943820225, 7.202247191011, 7.606741573034, 7.606741573034, 7.651685393258, 7.339887640449, 7.792134831461, 8.269662921348, 7.280898876404, 7.011235955056, 9.573033707865), [(-96, 0.971830985915, 96), (816, 1.326923076923, -816), (720, 1.277777777778, -720), (368, 1.125, -368), (538, 1.193943763518, -538), (699, 1.267508610792, -699), (588, 1.215859030837, -588), (604, 1.223042836041, -604), (604, 1.223042836041, -604), (748, 1.291731669267, -748), (92, 1.028571428571, -92), (708, 1.271889400922, -708), (780, 1.308056872038, -780), (732, 1.283720930233, -732), (592, 1.217647058824, -592), (-1015, 0.76542639242, 1015), (579, 1.211855104281, -579), (826, 1.332260659694, -826), (843, 1.341433778858, -843), (826, 1.332260659694, -826), (563, 1.204801746089, -563), (557, 1.202177858439, -557), (486, 1.171974522293, -486), (216, 1.06976744186, -216), (1136, 1.522058823529, -1136), (1107, 1.502040816327, -1107), (1136.0, 1.522058823529, -1136.0), (990, 1.426356589147, -990), (820, 1.329052969502, -820), (464, 1.162921348315, -464), (1153.256665266521, 1.534225929832, -1153.256665266521), (1151.256665266521, 1.532805838972, -1151.256665266521), (1142, 1.526267281106, -1142), (1128, 1.516483516484, -1128), (716.897430020558, 1.276250132967, -716.897430020558), (704, 1.269938650307, -704), (1075.325943202782, 1.480770070156, -1075.325943202782), (940.469905686912, 1.396566717809, -940.469905686912), (1175.198425932584, 1.549980138631, -1175.198425932584), (492, 1.174468085106, -492)], ([], [], (0.0, 0.0, 0.0, 0, 0), (0.0, 0.0, 0.0, 0, 0), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], True, ((0, 356, 'uncompressed', 'dict+state+props', 356, 24, 2492, 648),), [(7, 356, 1.0)]), [(1, 0, 'lit', 1, 'EXPECTED_SUBSCRIBE', -1, 7.067415730337, 7.067415730337), (2, 0, 'lit', 1, 'EXPECTED_PUBLISH', -1, 7.067415730337, 14.134831460674), (3, 0, 'lit', 1, 'EXPECTED_SUBSCRIBE', -1, 7.067415730337, 21.202247191011), (4, 0, 'lit', 1, 'ROS2_ARTIFACT_NAMES', -1, 7.067415730337, 28.269662921348), (5, 0, 'lit', 1, 'ROS2_ARTIFACT_SUFFIXES', -1, 7.067415730337, 35.337078651685), (6, 0, 'lit', 1, 'REQUIRED', -1, 7.067415730337, 42.404494382022), (7, 0, 'lit', 1, 'read', -1, 7.067415730337, 49.47191011236), (8, 0, 'lit', 1, 'root', -1, 7.067415730337, 56.539325842697), (9, 0, 'lit', 1, 'Path', -1, 7.067415730337, 63.606741573034), (10, 0, 'lit', 1, 'rel', -1, 7.067415730337, 70.674157303371)], [(347, 0, 'lit', 1, 'errors', -1, 7.067415730337, 2452.393258426975), (348, 0, 'lit', 1, 'error', -1, 7.067415730337, 2459.460674157312), (349, 0, 'lit', 1, 'errors', -1, 7.067415730337, 2466.528089887649), (350, 0, 'lit', 1, 'print', -1, 7.067415730337, 2473.595505617986), (351, 0, 'lit', 1, 'error', -1, 7.067415730337, 2480.662921348323), (352, 0, 'lit', 1, 'print', -1, 7.067415730337, 2487.73033707866), (353, 0, 'lit', 1, '__name__', -1, 7.067415730337, 2494.797752808997), (354, 0, 'lit', 1, 'exit', -1, 7.067415730337, 2501.865168539334), (355, 0, 'lit', 1, 'sys', -1, 7.067415730337, 2508.932584269671), (356, 0, 'lit', 1, 'main', -1, 7.067415730337, 2516.000000000008)], (), (), [(1, 1, 7.067415730337, 7.067415730337, 827.067415730337, 0.0, 0.0), (2, 2, 14.134831460674, 7.067415730337, 417.067415730337, 0.0, 1.0), (4, 4, 28.269662921348, 7.067415730337, 212.067415730337, 0.0, 1.0), (8, 8, 56.539325842697, 7.067415730337, 109.567415730337, 0.0, 1.0), (16, 16, 113.078651685393, 7.067415730337, 58.317415730337, 0.0, 1.0), (32, 32, 226.157303370787, 7.067415730337, 32.692415730337, 0.0, 1.0), (64, 64, 452.314606741573, 7.067415730337, 19.879915730337, 0.0, 1.0), (128, 128, 904.629213483146, 7.067415730337, 13.473665730337, 0.0, 1.0), (256, 256, 1809.258426966292, 7.067415730337, 10.270540730337, 0.0, 1.0), (356, 356, 2516.0, 7.067415730337, 9.370786516854, 0.0, 1.0)], [(9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.438202247191, 868, 2492, 356, 356, 0, 0.134831460674, 1.014492753623, 1), (9.168539325843, 772, 2492, 356, 356, 0, -0.134831460674, 0.985507246377, 1), (9.483146067416, 884, 2492, 356, 356, 0, 0.179775280899, 1.019323671498, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (10.786516853933, 1348, 2492, 356, 356, 0, 1.483146067416, 1.159420289855, 1), (8.584269662921, 564, 2492, 356, 356, 0, -0.719101123596, 0.92270531401, 1), (7.820224719101, 292, 2492, 356, 356, 0, -1.483146067416, 0.840579710145, 1), (8.674157303371, 596, 2492, 356, 356, 0, -0.629213483146, 0.932367149758, 1), (8.85393258427, 660, 2492, 356, 356, 0, -0.449438202247, 0.951690821256, 1), (10.202247191011, 1140, 2492, 356, 356, 0, 0.898876404494, 1.096618357488, 1), (7.101123595506, 36, 2492, 356, 356, 0, -2.202247191011, 0.763285024155, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.530864197531, 820, 2268, 324, 324, 0, 0.227493411014, 1.024452794179, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (9.303370786517, 820, 2492, 356, 356, 0, 0.0, 1.0, 1), (10.606741573034, 820, 1068, 178, 178, 0, 1.303370786517, 1.140096618357, 1), (11.595505617978, 818, 1246, 178, 178, 0, 2.292134831461, 1.246376811594, 1), (11.595505617978, 818, 1246, 178, 178, 0, 2.292134831461, 1.246376811594, 1), (11.595505617978, 818, 1246, 178, 178, 0, 2.292134831461, 1.246376811594, 1)], 0.5979897507806657, [], [(9.307042253521, 0.003671467004, 1.000394638362), (9.113402061856, -0.189968724661, 0.979580656407)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (6.635521324012, 4.859818434488, 5.046734528122, 5.732093538114, 5.40109628897, 5.087622423604, 5.303744156869, 5.272591474596, 5.272591474596, 4.992217334145, 6.269477307312, 5.070099039826, 4.929911969601, 5.023370016418, 5.295955986301, 8.424853512031, 5.321267540647, 4.840348008067, 4.807248283153, 4.840348008067, 5.352420222919, 5.364102478771, 5.502342506355, 6.028044019701, 4.236764789041, 4.293229025659, 13.169796430639, 4.225082533188, 1495.811615648362, 4.252341130177, 186.456591570625, 5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(3.509147936142, 1.578696246639, 0.269662921348, 1.028985507246, 46.984947195201), (0.947350183333, 1.156228236975, -2.292134831461, 0.753623188406, 12.684332250808), (1.217013104681, 1.200698553782, -2.022471910112, 0.782608695652, 16.294923297586), (2.205777149625, 1.363756382073, -1.033707865169, 0.888888888889, 29.533757135773), (1.728249059737, 1.285006862728, -1.511235955056, 0.837560386473, 23.140002157103), (1.276001868726, 1.210426435583, -1.963483146067, 0.788949275362, 17.084740089069), (1.587799621535, 1.261845239391, -1.651685393258, 0.822463768116, 21.259485986906), (1.54285580131, 1.254433519923, -1.696629213483, 0.817632850242, 20.657720812443), (1.54285580131, 1.254433519923, -1.696629213483, 0.817632850242, 20.657720812443), (1.138361419288, 1.187728044713, -2.101123595506, 0.774154589372, 15.241834242276), (2.981058048501, 1.491608542892, -0.258426966292, 0.972222222222, 39.91420639526), (1.25072096985, 1.206257343382, -1.988764044944, 0.786231884058, 16.746247178434), (1.048473778839, 1.172904605777, -2.191011235955, 0.764492753623, 14.03830389335), (1.183305239513, 1.195139764181, -2.056179775281, 0.778985507246, 15.843599416739), (1.576563666479, 1.259992309524, -1.662921348315, 0.821256038647, 21.109044693291), (6.090608610299, 2.00440688357, 2.851123595506, 1.306461352657, 81.548834403422), (1.613080520412, 1.266014331591, -1.626404494382, 0.82518115942, 21.597978897542), (0.919260295692, 1.151595912307, -2.320224719101, 0.750603864734, 12.308229016769), (0.871507486704, 1.143720960373, -2.36797752809, 0.745471014493, 11.668853518902), (0.919260295692, 1.151595912307, -2.320224719101, 0.750603864734, 12.308229016769), (1.658024340636, 1.273426051059, -1.581460674157, 0.830012077295, 22.199744072005), (1.674878273221, 1.27620544586, -1.564606741573, 0.831823671498, 22.425406012429), (1.874316475468, 1.309094950998, -1.365168539326, 0.853260869565, 25.095738974108), (2.63274344176, 1.434167717017, -0.606741573034, 0.934782608696, 35.250526293172), (0.048473778839, 1.007993847619, -3.191011235955, 0.657004830918, 0.649028761547), (0.129934452996, 1.021427589154, -3.109550561798, 0.665760869565, 1.739728140262), (12.936114228277, 3.133304405007, 9.696629213483, 2.042270531401, 173.205192538823), (0.031619846254, 1.005214452819, -3.207865168539, 0.655193236715, 0.423366821124), (2151.936114228277, 355.877416105537, 2148.696629213483, 231.958937198068, 28812.864699464484), (0.070945688951, 1.011699707353, -3.168539325843, 0.659420289855, 0.949911348779), (262.936114228277, 44.360993944573, 259.696629213483, 28.914251207729, 3520.523975489461), (1.225728188893, 1.202135764926, -2.0137568259, 0.78354546195, 16.411611957897), (7.936114228277, 2.308750614216, 4.696629213483, 1.504830917874, 106.25881687981), (1.261956924906, 1.208110273249, -1.977528089888, 0.787439613527, 16.896688472049), (-5.148155434645, 0.151013784156, -8.387640449438, 0.098429951691, -68.930069535741), (0.218906522651, 1.036100040616, -3.020578492143, 0.675324292511, 2.93099965992), (0.597715616797, 1.098569735529, -2.641769397997, 0.716041695143, 8.002978843865), (-4.061076782959, 0.330284748783, -7.300561797753, 0.215277777778, -54.374874378416), (-0.061634159174, 0.989835864082, -3.301119173968, 0.645169557388, -0.825236714702), (-5.178731710099, 0.145971427389, -8.418216724892, 0.095143371358, -69.339463700301), (1.857462542883, 1.306315556197, -1.38202247191, 0.851449275362, 24.870077033685), (-1.183196576925, 0.804878155449, -4.422681591719, 0.524615142919, -15.842144503458), (0.048473778839, 1.007993847619, -3.191011235955, 0.657004830918, 0.649028761547), (-6.015411992885, 0.007993847619, -9.254897007678, 0.005210345793, -80.542006203878), (0.458586138389, 1.075625787763, -2.780898876404, 0.701086956522, 6.140135978523), (0.936114228277, 1.154375307108, -2.303370786517, 0.752415458937, 12.533890957192), (-0.0, 1.0, -3.239485014794, 0.651794485125, -0.0), (0.005617977528, 1.000926464933, -3.233867037266, 0.652398349859, 0.075220646808), (0.478011526451, 1.078829243235, -2.761473488342, 0.703174951132, 6.400227843829), (-0.552504742093, 0.908886024095, -3.791989756887, 0.592406898112, -7.397638003508), (0.209358937095, 1.034525541044, -3.030126077699, 0.674298042373, 2.803164410067), (-0.200160245632, 0.96699142214, -3.439645260426, 0.630279676114, -2.68000059922), (0.185427390534, 1.030578971556, -3.05405762426, 0.671725690146, 2.48273834883), (0.105689165948, 1.017429280486, -3.133795848846, 0.663154794025, 1.415101321329), (0.0, 1.0, -3.239485014794, 0.651794485125, 0.0), (0.132422115864, 1.021837831524, -3.10706289893, 0.666028263279, 1.773036142836), (-0.386176480156, 0.936315343875, -3.62566149495, 0.610285177475, -5.170623142241), (0.323094682086, 1.05328178898, -2.916390332707, 0.686523261339, 4.326003592074), (-0.179917979484, 0.970329589597, -3.419402994277, 0.632455475253, -2.408971328464), (0.068375938267, 1.011275927819, -3.171109076527, 0.659144072692, 0.915504249847), (-0.03606102124, 0.994053149647, -3.275546036033, 0.647918360861, -0.482830934911), (-0.165055669796, 0.972780544356, -3.404540684589, 0.634052994048, -2.209975774957), (0.194371837518, 1.03205400709, -3.045113177275, 0.672687110172, 2.602498010404), (0.20059945091, 1.033081007536, -3.038885563883, 0.673356503399, 2.685881239524), (0.182542676731, 1.030103251216, -3.056942338063, 0.671415618252, 2.444114122042), (0.286619376895, 1.047266618747, -2.952865637898, 0.682602606554, 3.837625695358), (0.23295597089, 1.038416945777, -3.006529043903, 0.676834438518, 3.119111587846), (0.300947414782, 1.049629466338, -2.938537600011, 0.684142697583, 4.029467736727), (-5.989199129604, 0.012316630776, -9.228684144398, 0.008027912015, -80.191034965426), (0.283846761709, 1.046809384674, -2.955638253085, 0.682304583908, 3.80050238779), (-6.032763373653, 0.005132418261, -9.272248388447, 0.003345281918, -80.774328614906), (-4.652313128904, 0.232783514723, -7.891798143698, 0.151727011124, -62.291100482196), (-0.529216437397, 0.912726516079, -3.76870145219, 0.594910109608, -7.085824484574), (-5.970677946048, 0.015370973198, -9.210162960841, 0.010018715562, -79.94304974302)], [(55.363120125424, 1.827578215845, -509.559564447095, 0.193505722486), (53.768917226873, 1.803747774434, -511.153767345646, 0.190982532648), (64.253372458864, 1.960471361098, -500.669312113655, 0.207576575303), (114.682513718101, 2.71429554325, -450.240170854418, 0.287392197819), (80.511444023072, 2.203500038451, -484.411240549448, 0.233308683176), (54.102250560206, 1.808730503093, -510.820434012313, 0.191510108705), (54.102250560206, 1.808730503093, -510.820434012313, 0.191510108705), (65.012362919757, 1.971816891662, -499.910321652762, 0.208777850887), (74.026225872756, 2.106557791445, -490.896458699763, 0.223044345713), (48.870747454563, 1.730529021736, -516.051937117956, 0.183230061363), (42.978793770083, 1.642455002298, -521.943890802436, 0.173904700283), (-50.046486925309, 0.251895805996, -614.969171497828, 0.026670967901), (-61.597760039762, 0.079225227222, -626.520444612281, 0.00838844253), (-66.616850563389, 0.004198928645, -631.539535135908, 0.000444586565)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.089887640449, 0.089887640449, 7.067415730337, 253.15625, 7.067415730337), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.129213483146, 0.219101123596, 7.067415730337, 151.95652173913, 7.067415730337), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.11797752809, 0.337078651685, 7.067415730337, 152.785714285714, 7.067415730337), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.112359550562, 0.449438202247, 7.067415730337, 188.5, 7.067415730337), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.098314606742, 0.547752808989, 7.067415730337, 91.285714285714, 7.067415730337), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.016853932584, 0.564606741573, 7.067415730337, 7.0, 7.067415730337), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.039325842697, 0.60393258427, 7.067415730337, 129.5, 7.067415730337), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.044943820225, 0.648876404494, 7.067415730337, 72.0, 7.067415730337), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.050561797753, 0.699438202247, 7.067415730337, 145.5, 7.067415730337), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.699438202247, 0.0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.300561797753, 1.0, 7.067415730337, 16.857142857143, 7.067415730337)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (5, 0, 35.337078651685, 0.010669407805), 0.059908607, 0.014253212128, 9.307042253521, 0.003671467004, 1.000394638362, 6.063201619417, -0.000684152306, 0.003671467004, 9.344729344729, 0.041358558212, 1.004445545508, 6.042198655586, -0.021687116137, 0.041358558212), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('Path', 8, 0.022471910112, 5.475733430966, (8, 0, 56.539325842697, 0.017071052489), 0.085291891892, 0.020292300035, 9.307042253521, 0.003671467004, 1.000394638362, 6.065282957646, 0.001397185922, 0.003671467004, 9.35632183908, 0.052951052564, 1.005691598645, 6.044616580071, -0.019269191652, 0.052951052564), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (11, 0, 77.741573033708, 0.023472697172), 0.107436488872, 0.025560852487, 9.307042253521, 0.003671467004, 1.000394638362, 6.066651834577, 0.002766062854, 0.003671467004, 9.368115942029, 0.064745155512, 1.006959322271, 6.052006120113, -0.01187965161, 0.064745155512), ('_', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('append', 16, 0.044943820225, 4.475733430966, (16, 0, 113.078651685393, 0.034142104977), 0.139431101511, 0.033172880603, 9.307042253521, 0.003671467004, 1.000394638362, 6.0682354239, 0.004349652177, 0.003671467004, 9.411764705882, 0.108393919365, 1.011651037226, 6.072279857636, 0.008394085913, 0.108393919365), ('args', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('artifacts', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('base', 5, 0.01404494382, 6.153805336079, (5, 0, 35.337078651685, 0.010669407805), 0.059908607, 0.014253212128, 9.307042253521, 0.003671467004, 1.000394638362, 6.063201619417, -0.000684152306, 0.003671467004, 9.344729344729, 0.041358558212, 1.004445545508, 6.042198655586, -0.021687116137, 0.041358558212), ('bool', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('check', 5, 0.01404494382, 6.153805336079, (5, 0, 35.337078651685, 0.010669407805), 0.059908607, 0.014253212128, 9.307042253521, 0.003671467004, 1.000394638362, 6.063201619417, -0.000684152306, 0.003671467004, 9.344729344729, 0.041358558212, 1.004445545508, 6.042198655586, -0.021687116137, 0.041358558212), ('documented', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('dst', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('errors', 23, 0.064606741573, 3.952171474909, (23, 0, 162.550561797753, 0.049079275905), 0.176986066975, 0.04210780525, 9.307042253521, 0.003671467004, 1.000394638362, 6.069750320557, 0.005864548834, 0.003671467004, 9.465465465465, 0.162094678949, 1.017423220322, 6.113384848449, 0.049499076726, 0.162094678949), ('failures', 5, 0.01404494382, 6.153805336079, (5, 0, 35.337078651685, 0.010669407805), 0.059908607, 0.014253212128, 9.307042253521, 0.003671467004, 1.000394638362, 6.063201619417, -0.000684152306, 0.003671467004, 9.344729344729, 0.041358558212, 1.004445545508, 6.042198655586, -0.021687116137, 0.041358558212), ('findall', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('list', 7, 0.019662921348, 5.668378508909, (7, 0, 49.47191011236, 0.014937170928), 0.077256022676, 0.018380438714, 9.307042253521, 0.003671467004, 1.000394638362, 6.064700405264, 0.000814633541, 0.003671467004, 9.352435530086, 0.049064743569, 1.005273867364, 6.043168377395, -0.020717394328, 0.049064743569), ('main', 5, 0.01404494382, 6.153805336079, (5, 0, 35.337078651685, 0.010669407805), 0.059908607, 0.014253212128, 9.307042253521, 0.003671467004, 1.000394638362, 6.063201619417, -0.000684152306, 0.003671467004, 9.344729344729, 0.041358558212, 1.004445545508, 6.042198655586, -0.021687116137, 0.041358558212), ('missing', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('name', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('needle', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('ok', 9, 0.025280898876, 5.305808429524, (9, 0, 63.606741573034, 0.01920493405), 0.092975717364, 0.022120404542, 9.307042253521, 0.003671467004, 1.000394638362, 6.065792280089, 0.001906508366, 0.003671467004, 9.36023054755, 0.056859761034, 1.006111737599, 6.046606141692, -0.017279630031, 0.056859761034), ('parser', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('path', 8, 0.022471910112, 5.475733430966, (8, 0, 56.539325842697, 0.017071052489), 0.085291891892, 0.020292300035, 9.307042253521, 0.003671467004, 1.000394638362, 6.065282957646, 0.001397185922, 0.003671467004, 9.35632183908, 0.052951052564, 1.005691598645, 6.044616580071, -0.019269191652, 0.052951052564), ('print', 7, 0.019662921348, 5.668378508909, (7, 0, 49.47191011236, 0.014937170928), 0.077256022676, 0.018380438714, 9.307042253521, 0.003671467004, 1.000394638362, 6.064700405264, 0.000814633541, 0.003671467004, 9.352435530086, 0.049064743569, 1.005273867364, 6.043168377395, -0.020717394328, 0.049064743569), ('published', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('re', 5, 0.01404494382, 6.153805336079, (5, 0, 35.337078651685, 0.010669407805), 0.059908607, 0.014253212128, 9.307042253521, 0.003671467004, 1.000394638362, 6.063201619417, -0.000684152306, 0.003671467004, 9.344729344729, 0.041358558212, 1.004445545508, 6.042198655586, -0.021687116137, 0.041358558212), ('read', 6, 0.016853932584, 5.890770930245, (6, 0, 42.404494382022, 0.012803289367), 0.068817493173, 0.016372778094, 9.307042253521, 0.003671467004, 1.000394638362, 6.064019912531, 0.000134140808, 0.003671467004, 9.348571428571, 0.045200642055, 1.004858523119, 6.042331135586, -0.021554636137, 0.045200642055), ('read_text', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('rel', 16, 0.044943820225, 4.475733430966, (16, 0, 113.078651685393, 0.034142104977), 0.139431101511, 0.033172880603, 9.307042253521, 0.003671467004, 1.000394638362, 6.0682354239, 0.004349652177, 0.003671467004, 9.411764705882, 0.108393919365, 1.011651037226, 6.072279857636, 0.008394085913, 0.108393919365), ('replace', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('root', 15, 0.042134831461, 4.568842835358, (15, 0, 106.011235955056, 0.032008223416), 0.133435977377, 0.031746545051, 9.307042253521, 0.003671467004, 1.000394638362, 6.067964294208, 0.004078522485, 0.003671467004, 9.407624633431, 0.104253846914, 1.011206029439, 6.067544621821, 0.003658850097, 0.104253846914), ('s', 5, 0.01404494382, 6.153805336079, (5, 0, 35.337078651685, 0.010669407805), 0.059908607, 0.014253212128, 9.307042253521, 0.003671467004, 1.000394638362, 6.063201619417, -0.000684152306, 0.003671467004, 9.344729344729, 0.041358558212, 1.004445545508, 6.042198655586, -0.021687116137, 0.041358558212), ('sdf', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('self_test', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('set', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('shutil', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('sorted', 9, 0.025280898876, 5.305808429524, (9, 0, 63.606741573034, 0.01920493405), 0.092975717364, 0.022120404542, 9.307042253521, 0.003671467004, 1.000394638362, 6.065792280089, 0.001906508366, 0.003671467004, 9.36023054755, 0.056859761034, 1.006111737599, 6.046606141692, -0.017279630031, 0.056859761034), ('str', 13, 0.036516853933, 4.775293712825, (13, 0, 91.876404494382, 0.027740460294), 0.120870106332, 0.028756924118, 9.307042253521, 0.003671467004, 1.000394638362, 6.067360847171, 0.003475075448, 0.003671467004, 9.399416909621, 0.096046123104, 1.010323798256, 6.05905587301, -0.004829898713, 0.096046123104), ('subscribed', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('target', 3, 0.008426966292, 6.890770930245, (3, 0, 21.202247191011, 0.006401644683), 0.040249874513, 0.009576086447, 9.307042253521, 0.003671467004, 1.000394638362, 6.060793864566, -0.003091907158, 0.003671467004, 9.314447592068, 0.011076805551, 1.001190622819, 6.044649361406, -0.019236410317, 0.011076805551), ('tmp', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665), ('warnings', 13, 0.036516853933, 4.775293712825, (13, 0, 91.876404494382, 0.027740460294), 0.120870106332, 0.028756924118, 9.307042253521, 0.003671467004, 1.000394638362, 6.067360847171, 0.003475075448, 0.003671467004, 9.399416909621, 0.096046123104, 1.010323798256, 6.05905587301, -0.004829898713, 0.096046123104), ('work', 4, 0.011235955056, 6.475733430966, (4, 0, 28.269662921348, 0.008535526244), 0.050434116514, 0.011999079885, 9.307042253521, 0.003671467004, 1.000394638362, 6.062174780046, -0.001710991677, 0.003671467004, 9.318181818182, 0.014811031665, 1.001592007027, 6.042903872357, -0.020981899366, 0.014811031665)], (45, (0.037680467212, 0.014811031665, 0.011076805551, 0.162094678949), (0.003671467004, 0.003671467004, 0.003671467004, 0.003671467004)), ((0, 0, 0, 0, 41, 4), ([], [], [], [], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], ['append', 'errors', 'rel', 'root']), [('errors', 23, 3.952171474909, 162.550561797753, 0.162094678949, 0.003671467004), ('append', 16, 4.475733430966, 113.078651685393, 0.108393919365, 0.003671467004), ('rel', 16, 4.475733430966, 113.078651685393, 0.108393919365, 0.003671467004), ('root', 15, 4.568842835358, 106.011235955056, 0.104253846914, 0.003671467004), ('str', 13, 4.775293712825, 91.876404494382, 0.096046123104, 0.003671467004), ('warnings', 13, 4.775293712825, 91.876404494382, 0.096046123104, 0.003671467004), ('REQUIRED', 11, 5.016301812329, 77.741573033708, 0.064745155512, 0.003671467004), ('ok', 9, 5.305808429524, 63.606741573034, 0.056859761034, 0.003671467004), ('sorted', 9, 5.305808429524, 63.606741573034, 0.056859761034, 0.003671467004), ('Path', 8, 5.475733430966, 56.539325842697, 0.052951052564, 0.003671467004)], [('_', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('bool', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('documented', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('dst', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('findall', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('needle', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('published', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('read_text', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('replace', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004), ('self_test', 3, 6.890770930245, 21.202247191011, 0.011076805551, 0.003671467004)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-7z inventory")
 if any("identifier-7z" in t for t in md_texts): p.append("md identifier-7z anchor divergence")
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
  self.assertTrue(problems(src,["identifier-7z"]))
if __name__=="__main__": unittest.main()
