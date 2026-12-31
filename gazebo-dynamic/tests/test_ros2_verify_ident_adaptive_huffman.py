import ast,collections,math,os,unittest
# Distinct case-sensitively; online adaptive Huffman NYT rebuild profile.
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
 Bah0,ah_recs,ah_split,ahdec_ok,ah_final_paths,ah_counts=adhuff(x,decode=True,need_final=True)
 base=Bah0/N if N else 0.0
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
 emit=[len(r[4]) for r in ah_recs]
 ideal=emit
 new_recs=[r for r in ah_recs if not r[2]]
 rep_recs=[r for r in ah_recs if r[2]]
 first_pos={}; first_bits={}; attrib=collections.Counter()
 cum=0; cum_list=[]
 for r in ah_recs:
  cum+=len(r[4]); cum_list.append(cum)
  attrib[r[1]]+=len(r[4])
  if r[1] not in first_pos:
   first_pos[r[1]]=r[0]; first_bits[r[1]]=len(r[4])
 depths={v:len(ah_final_paths[v]) for v in freq if v in ah_final_paths}
 dvals=list(depths.values())
 dwmean=sum(freq[v]*depths[v] for v in depths)/N if N else 0.0
 kraft_ah=sum(2.0**-d for d in dvals)
 # static huffman lengths from earlier core: recompute via heap
 import heapq as _hq2
 _heap=[(freq[v],0,v,i,v,None,None) for i,v in enumerate(sorted(freq))]
 _hq2.heapify(_heap); _seq=len(_heap)
 while len(_heap)>1:
  a=_hq2.heappop(_heap); b=_hq2.heappop(_heap)
  _hq2.heappush(_heap,(a[0]+b[0],max(a[1],b[1])+1,min(a[2],b[2]),_seq,None,a,b)); _seq+=1
 static_len={}
 _stack=[(_heap[0],0)] if _heap else []
 while _stack:
  node,d=_stack.pop()
  if node[4] is not None: static_len[node[4]]=d
  else:
   _stack.append((node[5],d+1)); _stack.append((node[6],d+1))
 diffs=[abs(depths[v]-static_len[v]) for v in depths]
 if len(depths)>1:
  md=sum(dvals)/len(dvals); ms=sum(static_len[v] for v in depths)/len(depths)
  cov=sum((depths[v]-md)*(static_len[v]-ms) for v in depths)
  corr=cov/math.sqrt(sum((d-md)**2 for d in dvals)*sum((static_len[v]-ms)**2 for v in depths)) if dvals else 0.0
 else: corr=0.0
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Bah0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Bah0-N*Hbits,
  len(new_recs),len(rep_recs),
  ah_split["nyt"],ah_split["nyt"]/Bah0 if Bah0 else 0.0,
  ah_split["idx"],ah_split["idx"]/Bah0 if Bah0 else 0.0,
  ah_split["rep"],ah_split["rep"]/Bah0 if Bah0 else 0.0,
  sum(len(r[4]) for r in new_recs)/len(new_recs) if new_recs else 0.0,
  sum(len(r[4]) for r in rep_recs)/len(rep_recs) if rep_recs else 0.0,
  min(emit) if emit else 0,max(emit) if emit else 0,
  dwmean,min(dvals) if dvals else 0,max(dvals) if dvals else 0,
  med7(sorted(dvals)) if dvals else 0.0,
  math.sqrt(sum((d-sum(dvals)/len(dvals))**2 for d in dvals)/len(dvals)) if dvals else 0.0,
  kraft_ah,sum(diffs)/len(diffs) if diffs else 0.0,
  max(diffs) if diffs else 0,corr,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N,
  Bdmc0/N if N else 0.0,len(states0),Brans0/N if N else 0.0,E0,
  Btans0/N if N else 0.0,Et0,Bgol0/N if N else 0.0,m_star0,
  Bpm0/N if N else 0.0,Belias0/N if N else 0.0,
  totals0["gamma"]/N if N else 0.0,totals0["omega"]/N if N else 0.0))
 totals=(Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
 comp_rows=[tuple(r12(v) for v in (Bah0-Tx,Bah0/Tx if Tx else 0.0,Tx-Bah0)) for Tx in totals]
 def sym_row(v):
  return (v,first_pos.get(v,0),first_bits.get(v,0),attrib[v],
   r12(attrib[v]/Bah0) if Bah0 else 0.0,freq[v],
   ah_final_paths.get(v,""),depths.get(v,0))
 len_dist=[]
 for l in sorted(set(emit)):
  c=sum(1 for e in emit if e==l)
  len_dist.append((l,c,r12(c/N) if N else 0.0))
 depth_dist=[]
 for l in sorted(set(dvals)):
  c=sum(1 for d in dvals if d==l)
  depth_dist.append((l,c,r12(c/V) if V else 0.0))
 dist=(stats(emit),len_dist,depth_dist,
  [sym_row(v) for v in sorted(freq,key=lambda v:(-freq[v],v))[:10]],
  [sym_row(v) for v in sorted(freq,key=lambda v:(freq[v],v))[:10]],
  ahdec_ok)
 cw_top=[(r[0],r[1],r[2],r[3],r[4],len(r[4]),cum_list[r[0]-1]) for r in ah_recs[:10]]
 cw_bot=[(r[0],r[1],r[2],r[3],r[4],len(r[4]),cum_list[r[0]-1]) for r in ah_recs[-10:]]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  cumk=sum(emit[:k])
  row=[k,cumk,cumk/k if k else 0.0]
  row+=[cumk/k-prev,(cumk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cumk/k
 merges=pref
 def var_row(seq,**kw):
  kw=dict(kw); kw["detail"]=False
  out=adhuff(seq,**kw)
  B2,ok2=out[0],out[3]
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,nyt_w=0.5),var_row(x,nyt_w=2.0),var_row(x,nyt_w=4.0),
  var_row(x,retain_nyt=True),var_row(x,idx_order="first"),
  var_row(x,width_plus=True),var_row(x,update_before=True),
  var_row(x,alpha_init=0.5),var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Bah0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Bah0/(2*N) if N else 0.0))]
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
  out=adhuff(seq2,detail=False); B2=out[0]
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
 ent_comps=[(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   r12(ib/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib/sum(ideal) if ideal else 0.0)),r12(ib/(k*obs)) if obs else 0.0,r12(sum(first_pos[v] for v in ids_k)/len(ids_k)) if ids_k else 0.0,r12(sum(emit[i] for i in range(N) if x[i] in ids_k)/(k*obs)) if obs else 0.0))
  _cum_cov[0]+=ib/sum(ideal) if ideal else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(ideal[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib_g/sum(ideal) if ideal else 0.0)),r12(ib_g/gttok) if gttok else 0.0,r12(sum(first_pos[v] for v in ids_g)/len(ids_g)) if ids_g else 0.0,r12(sum(emit[i] for i in range(N) if x[i] in ids_g)/gttok) if gttok else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   out=adhuff(seq2,detail=False); B2=out[0]
   return Hb2,B2/N2 if N2 else 0.0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(first_pos[v],first_bits[v],attrib[v],r12(attrib[v]/Bah0) if Bah0 else 0.0),r12(term),r12(term/H) if H else 0.0,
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 2749, 7.72191011236, 1.658024340636, 1.273426051059, 0.78528313377, 590.256665266521, 100, 256, 628, 0.228446707894, 700, 0.2546380502, 1421, 0.516915241906, 13.28, 5.55078125, 2, 15, 6.112359550562, 4, 8, 7.0, 0.92736184955, 1.0, 0.0, 0, 1.0, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14, 6.134831460674, 269, 6.095505617978, 2158, 6.193820224719, 19, 6.112359550562, 7.738764044944, 7.938202247191, 8.696629213483), [(-6, 0.997822141561, 6), (-77, 0.972753007785, 77), (-347, 0.887919896641, 347), (573, 1.263327205882, -573), (544, 1.246712018141, -544), (573.0, 1.263327205882, -573.0), (427, 1.183893195521, -427), (257, 1.103130016051, -257), (-99, 0.965238764045, 99), (590.256665266521, 1.273426051059, -590.256665266521), (588.256665266521, 1.272247358495, -588.256665266521), (579, 1.266820276498, -579), (565, 1.2586996337, -565), (153.897430020558, 1.059303024012, -153.897430020558), (141, 1.054064417178, -141), (512.325943202782, 1.229057041926, -512.325943202782), (377.469905686912, 1.159167242529, -377.469905686912), (612.198425932584, 1.286502234631, -612.198425932584), (-71, 0.974822695035, 71)], ((7.72191011236, 6.5, 3.807690732061, 2, 15), [(2, 1, 0.002808988764), (3, 6, 0.016853932584), (4, 71, 0.199438202247), (5, 57, 0.160112359551), (6, 43, 0.120786516854), (7, 51, 0.143258426966), (8, 29, 0.081460674157), (9, 4, 0.011235955056), (10, 5, 0.01404494382), (11, 6, 0.016853932584), (12, 8, 0.022471910112), (13, 15, 0.042134831461), (14, 30, 0.084269662921), (15, 30, 0.084269662921)], [(4, 1, 0.01), (5, 8, 0.08), (6, 13, 0.13), (7, 46, 0.46), (8, 32, 0.32)], [('errors', 17, 11, 99, 0.036013095671, 23, '1000', 4), ('append', 37, 12, 78, 0.028373954165, 16, '11011', 5), ('rel', 10, 10, 74, 0.026918879593, 16, '11100', 5), ('root', 8, 10, 67, 0.024372499091, 15, '11010', 5), ('str', 11, 10, 55, 0.020007275373, 13, '10110', 5), ('warnings', 29, 11, 71, 0.025827573663, 13, '10111', 5), ('REQUIRED', 6, 9, 57, 0.020734812659, 11, '10010', 5), ('ok', 235, 14, 64, 0.023281193161, 9, '01010', 5), ('sorted', 56, 13, 52, 0.018915969443, 9, '01011', 5), ('Path', 9, 10, 51, 0.0185522008, 8, '111010', 6)], [('ArgumentParser', 307, 15, 15, 0.005456529647, 1, '00110010', 8), ('JSONDecodeError', 339, 15, 15, 0.005456529647, 1, '00110011', 8), ('OSError', 338, 15, 15, 0.005456529647, 1, '00110100', 8), ('TemporaryDirectory', 210, 14, 14, 0.005092761004, 1, '00110101', 8), ('__doc__', 310, 15, 15, 0.005456529647, 1, '00110110', 8), ('__file__', 319, 15, 15, 0.005456529647, 1, '00110111', 8), ('__name__', 353, 15, 15, 0.005456529647, 1, '00111000', 8), ('action', 323, 15, 15, 0.005456529647, 1, '00111001', 8), ('any', 152, 14, 14, 0.005092761004, 1, '00111010', 8), ('argparse', 308, 15, 15, 0.005456529647, 1, '00111011', 8)], True), [(1, 'EXPECTED_SUBSCRIBE', False, 0, '0000010', 7, 7), (2, 'EXPECTED_PUBLISH', False, 0, '10000001', 8, 15), (3, 'EXPECTED_SUBSCRIBE', True, 1, '11', 2, 17), (4, 'ROS2_ARTIFACT_NAMES', False, 0, '110000111', 9, 26), (5, 'ROS2_ARTIFACT_SUFFIXES', False, 0, '100001000', 9, 35), (6, 'REQUIRED', False, 0, '010000110', 9, 44), (7, 'read', False, 0, '001000011', 9, 53), (8, 'root', False, 0, '1111001010', 10, 63), (9, 'Path', False, 0, '1100000101', 10, 73), (10, 'rel', False, 0, '1011000101', 10, 83)], [(347, 'errors', True, 21, '1000', 4, 2658), (348, 'error', False, 0, '100001010100010', 15, 2673), (349, 'errors', True, 22, '1000', 4, 2677), (350, 'print', True, 5, '011110', 6, 2683), (351, 'error', True, 1, '01000111', 8, 2691), (352, 'print', True, 6, '100110', 6, 2697), (353, '__name__', False, 0, '010101110001101', 15, 2712), (354, 'exit', False, 0, '101101100100110', 15, 2727), (355, 'sys', False, 0, '011111011010111', 15, 2742), (356, 'main', True, 4, '1111010', 7, 2749)], (), (), [(1, 7, 7.0, 0.0, 0.0), (2, 15, 7.5, 0.5, 1.071428571429), (4, 26, 6.5, -1.0, 0.866666666667), (8, 63, 7.875, 1.375, 1.211538461538), (16, 124, 7.75, -0.125, 0.984126984127), (32, 219, 6.84375, -0.90625, 0.883064516129), (64, 444, 6.9375, 0.09375, 1.013698630137), (128, 873, 6.8203125, -0.1171875, 0.983108108108), (256, 1879, 7.33984375, 0.51953125, 1.076174112257), (356, 2749, 7.72191011236, 0.38206636236, 1.052053746016)], [(7.980337078652, 0.258426966292, 1.033466715169, 1), (7.567415730337, -0.154494382022, 0.979992724627, 1), (7.345505617978, -0.376404494382, 0.951255001819, 1), (7.72191011236, 0.0, 1.0, 1), (7.72191011236, 0.0, 1.0, 1), (7.72191011236, 0.0, 1.0, 1), (5.519662921348, -2.202247191011, 0.714805383776, 1), (6.573033707865, -1.148876404494, 0.851218624955, 1), (7.710674157303, -0.011235955056, 0.998544925427, 1), (6.845505617978, -0.876404494382, 0.886504183339, 1), (7.018518518519, -0.703391593841, 0.908909637174, 1), (6.845505617978, -0.876404494382, 0.886504183339, 1), (5.648876404494, -2.073033707865, 0.73153874136, 1), (7.230337078652, -0.491573033708, 0.93634048745, 1), (7.747191011236, 0.025280898876, 1.003273917788, 1)], 0.5979897507806657, [], [(7.742296918768, 0.020386806408, 1.002640124802), (7.701408450704, -0.020501661655, 0.997345001255)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (5.364102478771, 5.502342506355, 6.028044019701, 4.236764789041, 4.293229025659, 13.169796430639, 4.225082533188, 1495.811615648362, 4.252341130177, 186.456591570625, 5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(1.674878273221, 1.27620544586, 0.016853932584, 1.002182611859, 22.425406012429), (1.874316475468, 1.309094950998, 0.216292134831, 1.028010185522, 25.095738974108), (2.63274344176, 1.434167717017, 0.974719101124, 1.126227719171, 35.250526293172), (0.048473778839, 1.007993847619, -1.609550561798, 0.791560567479, 0.649028761547), (0.129934452996, 1.021427589154, -1.52808988764, 0.80210985813, 1.739728140262), (12.936114228277, 3.133304405007, 11.27808988764, 2.460531102219, 173.205192538823), (0.031619846254, 1.005214452819, -1.626404494382, 0.78937795562, 0.423366821124), (2151.936114228277, 355.877416105537, 2150.27808988764, 279.464532557294, 28812.864699464484), (0.070945688951, 1.011699707353, -1.587078651685, 0.794470716624, 0.949911348779), (262.936114228277, 44.360993944573, 261.27808988764, 34.835940341943, 3520.523975489461), (1.225728188893, 1.202135764926, -0.432296151743, 0.944016940698, 16.411611957897), (7.936114228277, 2.308750614216, 6.27808988764, 1.813022917425, 106.25881687981), (1.261956924906, 1.208110273249, -0.39606741573, 0.948708621317, 16.896688472049), (-5.148155434645, 0.151013784156, -6.806179775281, 0.118588577665, -68.930069535741), (0.218906522651, 1.036100040616, -1.439117817985, 0.813631886794, 2.93099965992), (0.597715616797, 1.098569735529, -1.06030872384, 0.862688284581, 8.002978843865), (-4.061076782959, 0.330284748783, -5.719101123596, 0.259367042561, -54.374874378416), (-0.061634159174, 0.989835864082, -1.719658499811, 0.777301409264, -0.825236714702), (-5.178731710099, 0.145971427389, -6.836756050735, 0.114628899941, -69.339463700301), (1.857462542883, 1.306315556197, 0.199438202247, 1.025827573663, 24.870077033685), (-1.183196576925, 0.804878155449, -2.841220917561, 0.632057240214, -15.842144503458), (0.048473778839, 1.007993847619, -1.609550561798, 0.791560567479, 0.649028761547), (-6.015411992885, 0.007993847619, -7.673436333521, 0.006277433709, -80.542006203878), (0.458586138389, 1.075625787763, -1.199438202247, 0.844670789378, 6.140135978523), (0.936114228277, 1.154375307108, -0.72191011236, 0.906511458712, 12.533890957192), (-0.0, 1.0, -1.658024340636, 0.78528313377, -0.0), (0.005617977528, 1.000926464933, -1.652406363108, 0.786010671056, 0.075220646808), (0.478011526451, 1.078829243235, -1.180012814185, 0.847186408931, 6.400227843829), (-0.552504742093, 0.908886024095, -2.210529082729, 0.713732865241, -7.397638003508), (0.209358937095, 1.034525541044, -1.448665403541, 0.812395458836, 2.803164410067), (-0.200160245632, 0.96699142214, -1.858184586269, 0.759362054306, -2.68000059922), (0.185427390534, 1.030578971556, -1.472596950102, 0.809296284381, 2.48273834883), (0.105689165948, 1.017429280486, -1.552335174688, 0.798970053769, 1.415101321329), (0.0, 1.0, -1.658024340636, 0.78528313377, 0.0), (0.132422115864, 1.021837831524, -1.525602224772, 0.802432014544, 1.773036142836), (-0.386176480156, 0.936315343875, -2.044200820792, 0.735272647435, -5.170623142241), (0.323094682086, 1.05328178898, -1.33492965855, 0.827124423993, 4.326003592074), (-0.179917979484, 0.970329589597, -1.83794232012, 0.761983460908, -2.408971328464), (0.068375938267, 1.011275927819, -1.58964840237, 0.794137929704, 0.915504249847), (-0.03606102124, 0.994053149647, -1.694085361876, 0.780613172489, -0.482830934911), (-0.165055669796, 0.972780544356, -1.823080010432, 0.763908154342, -2.209975774957), (0.194371837518, 1.03205400709, -1.463652503118, 0.810454604907, 2.602498010404), (0.20059945091, 1.033081007536, -1.457424889726, 0.811261091036, 2.685881239524), (0.182542676731, 1.030103251216, -1.475481663906, 0.808922709221, 2.444114122042), (0.286619376895, 1.047266618747, -1.371404963741, 0.822400812262, 3.837625695358), (0.23295597089, 1.038416945777, -1.425068369746, 0.81545131334, 3.119111587846), (0.300947414782, 1.049629466338, -1.357076925854, 0.824256316623, 4.029467736727), (-5.989199129604, 0.012316630776, -7.647223470241, 0.009672042413, -80.191034965426), (0.283846761709, 1.046809384674, -1.374177578927, 0.822041754057, 3.80050238779), (-6.032763373653, 0.005132418261, -7.69078771429, 0.004030401496, -80.774328614906), (-4.652313128904, 0.232783514723, -6.310337469541, 0.182800967931, -62.291100482196), (-0.529216437397, 0.912726516079, -2.187240778033, 0.716748738822, -7.085824484574), (-5.970677946048, 0.015370973198, -7.628702286684, 0.012070566002, -79.94304974302)], [(55.363120125424, 1.827578215845, -88.857764645711, 0.579109797779), (53.768917226873, 1.803747774434, -90.451967544262, 0.571558579458), (64.253372458864, 1.960471361098, -79.967512312271, 0.621220018729), (114.682513718101, 2.71429554325, -29.538371053034, 0.8600863862), (80.511444023072, 2.203500038451, -63.709440748063, 0.698229192387), (54.102250560206, 1.808730503093, -90.118634210929, 0.573137470561), (54.102250560206, 1.808730503093, -90.118634210929, 0.573137470561), (65.012362919757, 1.971816891662, -79.208521851378, 0.624815108588), (74.026225872756, 2.106557791445, -70.194658898379, 0.667510832662), (48.870747454563, 1.730529021736, -95.350137316572, 0.548357549427), (42.978793770083, 1.642455002298, -101.242091001052, 0.520449289664), (-50.046486925309, 0.251895805996, -194.267371696444, 0.079818925399), (-61.597760039762, 0.079225227222, -205.818644810897, 0.025104318337), (-66.616850563389, 0.004198928645, -210.837735334524, 0.001330526211)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.168788650418, 0.168788650418, 14.5, 253.15625, 14.5), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.170971262277, 0.339759912696, 10.217391304348, 151.95652173913, 10.217391304348), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.137504547108, 0.477264459804, 9.0, 152.785714285714, 9.0), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.120043652237, 0.597308112041, 8.25, 188.5, 8.25), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.09494361586, 0.692251727901, 7.457142857143, 91.285714285714, 7.457142857143), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.012368133867, 0.704619861768, 5.666666666667, 7.0, 5.666666666667), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.033466715169, 0.738086576937, 6.571428571429, 129.5, 6.571428571429), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.037468170244, 0.775554747181, 6.4375, 72.0, 6.4375), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.042197162605, 0.817751909785, 6.444444444444, 145.5, 6.444444444444), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.817751909785, 0.0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.182248090215, 1.0, 4.682242990654, 16.857142857143, 4.682242990654)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (2, 8, 29, 0.010549290651), 0.059908607, 0.014253212128, 7.721126760563, -0.000783351796, 0.99989855466, 6.063201619417, -0.000684152306, -0.000783351796, 7.703703703704, -0.018206408656, 0.997642240276, 6.042198655586, -0.021687116137, -0.018206408656), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (1, 7, 18, 0.006547835577), 0.050434116514, 0.011999079885, 7.715492957746, -0.006417154613, 0.999168967973, 6.062174780046, -0.001710991677, -0.006417154613, 7.713068181818, -0.008841930541, 0.998854955521, 6.042903872357, -0.020981899366, -0.008841930541), ('Path', 8, 0.022471910112, 5.475733430966, (9, 10, 51, 0.0185522008), 0.085291891892, 0.020292300035, 7.721126760563, -0.000783351796, 0.99989855466, 6.065282957646, 0.001397185922, -0.000783351796, 7.724137931034, 0.002227818675, 1.000288506165, 6.044616580071, -0.019269191652, 0.002227818675), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (6, 9, 57, 0.020734812659), 0.107436488872, 0.025560852487, 7.707042253521, -0.014867858838, 0.998074587942, 6.066651834577, 0.002766062854, -0.014867858838, 7.739130434783, 0.017220322423, 1.002230059943, 6.052006120113, -0.01187965161, 0.017220322423), ('_', 3, 0.008426966292, 6.890770930245, (232, 14, 29, 0.010549290651), 0.040249874513, 0.009576086447, 7.729577464789, 0.007667352429, 1.000992934691, 6.060793864566, -0.003091907158, 0.007667352429, 7.71104815864, -0.010861953719, 0.998593359213, 6.044649361406, -0.019236410317, -0.010861953719), ('append', 16, 0.044943820225, 4.475733430966, (37, 12, 78, 0.028373954165), 0.139431101511, 0.033172880603, 7.732394366197, 0.010484253838, 1.001357728034, 6.0682354239, 0.004349652177, 0.010484253838, 7.788235294118, 0.066325181758, 1.008589219609, 6.072279857636, 0.008394085913, 0.066325181758), ('args', 4, 0.011235955056, 6.475733430966, (325, 15, 37, 0.013459439796), 0.050434116514, 0.011999079885, 7.723943661972, 0.002033549612, 1.000263348004, 6.062174780046, -0.001710991677, 0.002033549612, 7.704545454545, -0.017364657814, 0.997751248388, 6.042903872357, -0.020981899366, -0.017364657814), ('artifacts', 4, 0.011235955056, 6.475733430966, (129, 13, 33, 0.012004365224), 0.050434116514, 0.011999079885, 7.729577464789, 0.007667352429, 1.000992934691, 6.062174780046, -0.001710991677, 0.007667352429, 7.710227272727, -0.011682839632, 0.998487053143, 6.042903872357, -0.020981899366, -0.011682839632), ('base', 5, 0.01404494382, 6.153805336079, (213, 14, 42, 0.015278283012), 0.059908607, 0.014253212128, 7.729577464789, 0.007667352429, 1.000992934691, 6.063201619417, -0.000684152306, 0.007667352429, 7.706552706553, -0.015357405807, 0.998011190809, 6.042198655586, -0.021687116137, -0.015357405807), ('bool', 3, 0.008426966292, 6.890770930245, (206, 14, 29, 0.010549290651), 0.040249874513, 0.009576086447, 7.729577464789, 0.007667352429, 1.000992934691, 6.060793864566, -0.003091907158, 0.007667352429, 7.71388101983, -0.00802909253, 0.998960219374, 6.044649361406, -0.019236410317, -0.00802909253), ('check', 5, 0.01404494382, 6.153805336079, (18, 11, 39, 0.014186977083), 0.059908607, 0.014253212128, 7.72676056338, 0.004850451021, 1.000628141347, 6.063201619417, -0.000684152306, 0.004850451021, 7.706552706553, -0.015357405807, 0.998011190809, 6.042198655586, -0.021687116137, -0.015357405807), ('documented', 3, 0.008426966292, 6.890770930245, (86, 13, 25, 0.009094216079), 0.040249874513, 0.009576086447, 7.723943661972, 0.002033549612, 1.000263348004, 6.060793864566, -0.003091907158, 0.002033549612, 7.702549575071, -0.019360537289, 0.997492778729, 6.044649361406, -0.019236410317, -0.019360537289), ('dst', 3, 0.008426966292, 6.890770930245, (218, 14, 29, 0.010549290651), 0.040249874513, 0.009576086447, 7.721126760563, -0.000783351796, 0.99989855466, 6.060793864566, -0.003091907158, -0.000783351796, 7.705382436261, -0.016527676099, 0.99785963889, 6.044649361406, -0.019236410317, -0.016527676099), ('errors', 23, 0.064606741573, 3.952171474909, (17, 11, 99, 0.036013095671), 0.176986066975, 0.04210780525, 7.723943661972, 0.002033549612, 1.000263348004, 6.069750320557, 0.005864548834, 0.002033549612, 7.867867867868, 0.145957755508, 1.018901768265, 6.113384848449, 0.049499076726, 0.145957755508), ('failures', 5, 0.01404494382, 6.153805336079, (209, 15, 43, 0.015642051655), 0.059908607, 0.014253212128, 7.732394366197, 0.010484253838, 1.001357728034, 6.063201619417, -0.000684152306, 0.010484253838, 7.712250712251, -0.009659400109, 0.998749091874, 6.042198655586, -0.021687116137, -0.009659400109), ('findall', 3, 0.008426966292, 6.890770930245, (49, 12, 24, 0.008730447435), 0.040249874513, 0.009576086447, 7.723943661972, 0.002033549612, 1.000263348004, 6.060793864566, -0.003091907158, 0.002033549612, 7.70821529745, -0.013694814909, 0.998226499051, 6.044649361406, -0.019236410317, -0.013694814909), ('list', 7, 0.019662921348, 5.668378508909, (22, 11, 37, 0.013459439796), 0.077256022676, 0.018380438714, 7.738028169014, 0.016118056655, 1.002087314721, 6.064700405264, 0.000814633541, 0.016118056655, 7.719197707736, -0.002712404623, 0.999648739161, 6.043168377395, -0.020717394328, -0.002712404623), ('main', 5, 0.01404494382, 6.153805336079, (60, 13, 38, 0.013823208439), 0.059908607, 0.014253212128, 7.729577464789, 0.007667352429, 1.000992934691, 6.063201619417, -0.000684152306, 0.007667352429, 7.712250712251, -0.009659400109, 0.998749091874, 6.042198655586, -0.021687116137, -0.009659400109), ('missing', 4, 0.011235955056, 6.475733430966, (282, 14, 36, 0.013095671153), 0.050434116514, 0.011999079885, 7.723943661972, 0.002033549612, 1.000263348004, 6.062174780046, -0.001710991677, 0.002033549612, 7.704545454545, -0.017364657814, 0.997751248388, 6.042903872357, -0.020981899366, -0.017364657814), ('name', 4, 0.011235955056, 6.475733430966, (149, 14, 36, 0.013095671153), 0.050434116514, 0.011999079885, 7.72676056338, 0.004850451021, 1.000628141347, 6.062174780046, -0.001710991677, 0.004850451021, 7.704545454545, -0.017364657814, 0.997751248388, 6.042903872357, -0.020981899366, -0.017364657814), ('needle', 3, 0.008426966292, 6.890770930245, (245, 15, 30, 0.010913059294), 0.040249874513, 0.009576086447, 7.72676056338, 0.004850451021, 1.000628141347, 6.060793864566, -0.003091907158, 0.004850451021, 7.71104815864, -0.010861953719, 0.998593359213, 6.044649361406, -0.019236410317, -0.010861953719), ('ok', 9, 0.025280898876, 5.305808429524, (235, 14, 64, 0.023281193161), 0.092975717364, 0.022120404542, 7.72676056338, 0.004850451021, 1.000628141347, 6.065792280089, 0.001906508366, 0.004850451021, 7.731988472622, 0.010078360263, 1.001305164152, 6.046606141692, -0.017279630031, 0.010078360263), ('parser', 4, 0.011235955056, 6.475733430966, (306, 15, 37, 0.013459439796), 0.050434116514, 0.011999079885, 7.723943661972, 0.002033549612, 1.000263348004, 6.062174780046, -0.001710991677, 0.002033549612, 7.704545454545, -0.017364657814, 0.997751248388, 6.042903872357, -0.020981899366, -0.017364657814), ('path', 8, 0.022471910112, 5.475733430966, (135, 13, 52, 0.018915969443), 0.085291891892, 0.020292300035, 7.723943661972, 0.002033549612, 1.000263348004, 6.065282957646, 0.001397185922, 0.002033549612, 7.724137931034, 0.002227818675, 1.000288506165, 6.044616580071, -0.019269191652, 0.002227818675), ('print', 7, 0.019662921348, 5.668378508909, (237, 15, 55, 0.020007275373), 0.077256022676, 0.018380438714, 7.72676056338, 0.004850451021, 1.000628141347, 6.064700405264, 0.000814633541, 0.004850451021, 7.724928366762, 0.003018254403, 1.000390868886, 6.043168377395, -0.020717394328, 0.003018254403), ('published', 3, 0.008426966292, 6.890770930245, (64, 12, 23, 0.008366678792), 0.040249874513, 0.009576086447, 7.723943661972, 0.002033549612, 1.000263348004, 6.060793864566, -0.003091907158, 0.002033549612, 7.70821529745, -0.013694814909, 0.998226499051, 6.044649361406, -0.019236410317, -0.013694814909), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (132, 14, 33, 0.012004365224), 0.050434116514, 0.011999079885, 7.732394366197, 0.010484253838, 1.001357728034, 6.062174780046, -0.001710991677, 0.010484253838, 7.713068181818, -0.008841930541, 0.998854955521, 6.042903872357, -0.020981899366, -0.008841930541), ('re', 5, 0.01404494382, 6.153805336079, (50, 12, 35, 0.01273190251), 0.059908607, 0.014253212128, 7.721126760563, -0.000783351796, 0.99989855466, 6.063201619417, -0.000684152306, -0.000783351796, 7.717948717949, -0.003961394411, 0.999486992939, 6.042198655586, -0.021687116137, -0.003961394411), ('read', 6, 0.016853932584, 5.890770930245, (7, 9, 34, 0.012368133867), 0.068817493173, 0.016372778094, 7.712676056338, -0.009234056022, 0.998804174629, 6.064019912531, 0.000134140808, -0.009234056022, 7.7, -0.02191011236, 0.997162604583, 6.042331135586, -0.021554636137, -0.02191011236), ('read_text', 3, 0.008426966292, 6.890770930245, (13, 10, 24, 0.008730447435), 0.040249874513, 0.009576086447, 7.723943661972, 0.002033549612, 1.000263348004, 6.060793864566, -0.003091907158, 0.002033549612, 7.699716713881, -0.022193398479, 0.997125918567, 6.044649361406, -0.019236410317, -0.022193398479), ('rel', 16, 0.044943820225, 4.475733430966, (10, 10, 74, 0.026918879593), 0.139431101511, 0.033172880603, 7.723943661972, 0.002033549612, 1.000263348004, 6.0682354239, 0.004349652177, 0.002033549612, 7.788235294118, 0.066325181758, 1.008589219609, 6.072279857636, 0.008394085913, 0.066325181758), ('replace', 3, 0.008426966292, 6.890770930245, (251, 15, 30, 0.010913059294), 0.040249874513, 0.009576086447, 7.72676056338, 0.004850451021, 1.000628141347, 6.060793864566, -0.003091907158, 0.004850451021, 7.70821529745, -0.013694814909, 0.998226499051, 6.044649361406, -0.019236410317, -0.013694814909), ('root', 15, 0.042134831461, 4.568842835358, (8, 10, 67, 0.024372499091), 0.133435977377, 0.031746545051, 7.723943661972, 0.002033549612, 1.000263348004, 6.067964294208, 0.004078522485, 0.002033549612, 7.774193548387, 0.052283436028, 1.006770790551, 6.067544621821, 0.003658850097, 0.052283436028), ('s', 5, 0.01404494382, 6.153805336079, (87, 13, 35, 0.01273190251), 0.059908607, 0.014253212128, 7.729577464789, 0.007667352429, 1.000992934691, 6.063201619417, -0.000684152306, 0.007667352429, 7.709401709402, -0.012508402958, 0.998380141341, 6.042198655586, -0.021687116137, -0.012508402958), ('sdf', 4, 0.011235955056, 6.475733430966, (101, 13, 31, 0.011276827937), 0.050434116514, 0.011999079885, 7.723943661972, 0.002033549612, 1.000263348004, 6.062174780046, -0.001710991677, 0.002033549612, 7.701704545455, -0.020205566905, 0.99738334601, 6.042903872357, -0.020981899366, -0.020205566905), ('self_test', 3, 0.008426966292, 6.890770930245, (196, 14, 29, 0.010549290651), 0.040249874513, 0.009576086447, 7.732394366197, 0.010484253838, 1.001357728034, 6.060793864566, -0.003091907158, 0.010484253838, 7.71104815864, -0.010861953719, 0.998593359213, 6.044649361406, -0.019236410317, -0.010861953719), ('set', 3, 0.008426966292, 6.890770930245, (48, 12, 24, 0.008730447435), 0.040249874513, 0.009576086447, 7.721126760563, -0.000783351796, 0.99989855466, 6.060793864566, -0.003091907158, -0.000783351796, 7.70821529745, -0.013694814909, 0.998226499051, 6.044649361406, -0.019236410317, -0.013694814909), ('shutil', 3, 0.008426966292, 6.890770930245, (227, 14, 29, 0.010549290651), 0.040249874513, 0.009576086447, 7.732394366197, 0.010484253838, 1.001357728034, 6.060793864566, -0.003091907158, 0.010484253838, 7.71388101983, -0.00802909253, 0.998960219374, 6.044649361406, -0.019236410317, -0.00802909253), ('sorted', 9, 0.025280898876, 5.305808429524, (56, 13, 52, 0.018915969443), 0.092975717364, 0.022120404542, 7.72676056338, 0.004850451021, 1.000628141347, 6.065792280089, 0.001906508366, 0.004850451021, 7.726224783862, 0.004314671502, 1.000558757022, 6.046606141692, -0.017279630031, 0.004314671502), ('str', 13, 0.036516853933, 4.775293712825, (11, 10, 55, 0.020007275373), 0.120870106332, 0.028756924118, 7.729577464789, 0.007667352429, 1.000992934691, 6.067360847171, 0.003475075448, 0.007667352429, 7.758017492711, 0.036107380352, 1.004675964862, 6.05905587301, -0.004829898713, 0.036107380352), ('subscribed', 3, 0.008426966292, 6.890770930245, (47, 12, 23, 0.008366678792), 0.040249874513, 0.009576086447, 7.715492957746, -0.006417154613, 0.999168967973, 6.060793864566, -0.003091907158, -0.006417154613, 7.705382436261, -0.016527676099, 0.99785963889, 6.044649361406, -0.019236410317, -0.016527676099), ('target', 3, 0.008426966292, 6.890770930245, (257, 15, 30, 0.010913059294), 0.040249874513, 0.009576086447, 7.723943661972, 0.002033549612, 1.000263348004, 6.060793864566, -0.003091907158, 0.002033549612, 7.70821529745, -0.013694814909, 0.998226499051, 6.044649361406, -0.019236410317, -0.013694814909), ('tmp', 4, 0.011235955056, 6.475733430966, (212, 14, 34, 0.012368133867), 0.050434116514, 0.011999079885, 7.735211267606, 0.013301155246, 1.001722521378, 6.062174780046, -0.001710991677, 0.013301155246, 7.710227272727, -0.011682839632, 0.998487053143, 6.042903872357, -0.020981899366, -0.011682839632), ('warnings', 13, 0.036516853933, 4.775293712825, (29, 11, 71, 0.025827573663), 0.120870106332, 0.028756924118, 7.723943661972, 0.002033549612, 1.000263348004, 6.067360847171, 0.003475075448, 0.002033549612, 7.755102040816, 0.033191928457, 1.004298409069, 6.05905587301, -0.004829898713, 0.033191928457), ('work', 4, 0.011235955056, 6.475733430966, (248, 14, 35, 0.01273190251), 0.050434116514, 0.011999079885, 7.729577464789, 0.007667352429, 1.000992934691, 6.062174780046, -0.001710991677, 0.007667352429, 7.710227272727, -0.011682839632, 0.998487053143, 6.042903872357, -0.020981899366, -0.011682839632)], (45, (-9.2849153e-05, -0.010861953719, -0.022193398479, 0.145957755508), (0.003661092648, 0.002033549612, -0.014867858838, 0.016118056655)), ((0, 25, 8, 4, 7, 1), ([], ['EXPECTED_PUBLISH', '_', 'args', 'artifacts', 'base', 'check', 'documented', 'dst', 'findall', 'missing', 'name', 'needle', 'parser', 'published', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'subscribed', 'target', 'tmp', 'work'], ['EXPECTED_SUBSCRIBE', 'bool', 'failures', 'list', 'main', 'rcl_hits', 're', 'shutil'], ['Path', 'path', 'print', 'sorted'], ['REQUIRED', 'append', 'ok', 'rel', 'root', 'str', 'warnings'], ['errors']), [('errors', 23, 3.952171474909, 17, 0.145957755508, 0.002033549612), ('append', 16, 4.475733430966, 37, 0.066325181758, 0.010484253838), ('rel', 16, 4.475733430966, 10, 0.066325181758, 0.002033549612), ('root', 15, 4.568842835358, 8, 0.052283436028, 0.002033549612), ('str', 13, 4.775293712825, 11, 0.036107380352, 0.007667352429), ('warnings', 13, 4.775293712825, 29, 0.033191928457, 0.002033549612), ('REQUIRED', 11, 5.016301812329, 6, 0.017220322423, -0.014867858838), ('ok', 9, 5.305808429524, 235, 0.010078360263, 0.004850451021), ('sorted', 9, 5.305808429524, 56, 0.004314671502, 0.004850451021), ('Path', 8, 5.475733430966, 9, 0.002227818675, -0.000783351796)], [('_', 3, 6.890770930245, 232, -0.010861953719, 0.007667352429), ('bool', 3, 6.890770930245, 206, -0.00802909253, 0.007667352429), ('documented', 3, 6.890770930245, 86, -0.019360537289, 0.002033549612), ('dst', 3, 6.890770930245, 218, -0.016527676099, -0.000783351796), ('findall', 3, 6.890770930245, 49, -0.013694814909, 0.002033549612), ('needle', 3, 6.890770930245, 245, -0.010861953719, 0.004850451021), ('published', 3, 6.890770930245, 64, -0.013694814909, 0.002033549612), ('read_text', 3, 6.890770930245, 13, -0.022193398479, 0.002033549612), ('replace', 3, 6.890770930245, 251, -0.013694814909, 0.004850451021), ('self_test', 3, 6.890770930245, 196, -0.010861953719, 0.010484253838)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-adaptive-huffman inventory")
 if any("identifier-adaptive-huffman" in t for t in md_texts): p.append("md identifier-adaptive-huffman anchor divergence")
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
  self.assertTrue(problems(src,["identifier-adaptive-huffman"]))
if __name__=="__main__": unittest.main()
