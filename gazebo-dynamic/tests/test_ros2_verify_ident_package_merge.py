import ast,collections,math,os,unittest
# Distinct case-sensitively; length-limited Huffman package-merge profile.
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
 base=Bpm0/N if N else 0.0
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
 lens_tok=[pm_len0[t] for t in x]
 ideal=lens_tok
 len_types=[pm_len0[v] for v in freq]
 wmean=sum(freq[v]*pm_len0[v] for v in freq)/N if N else 0.0
 wvar=sum(freq[v]*(pm_len0[v]-wmean)**2 for v in freq)/N if N else 0.0
 cap_types=sum(1 for v in freq if pm_len0[v]==Luse0)
 cap_tok=sum(freq[v] for v in freq if pm_len0[v]==Luse0)
 one_types=sum(1 for v in freq if pm_len0[v]==1)
 one_tok=sum(freq[v] for v in freq if pm_len0[v]==1)
 huff_total=N*Lhuff
 profile=[]
 for Lv in (4,5,6,7,8,9,10,11,12,16):
  fv,Luv,Bv,lv,cv,okv,kv=packmerge(x,L=Lv)
  capv=sum(1 for v in freq if lv[v]==Luv) if lv else 0
  profile.append((Lv,fv,Bv if fv else 0,
   r12(Bv/N) if fv and N else 0.0,
   r12(Bv/N-base) if fv and N else 0.0,
   r12((Bv/N)/base) if fv and N and base else 0.0,
   r12(1-kv) if fv else 0.0,capv if fv else 0))
 smallest_huff=None
 for row in profile:
  if row[1] and abs(row[2]-huff_total)<0.5:
   smallest_huff=row[0]; break
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  feas0,Luse0,Bpm0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,kraft0,1-kraft0,
  min(len_types) if len_types else 0,max(len_types) if len_types else 0,
  sum(len_types)/V if V else 0.0,med7(sorted(len_types)) if len_types else 0.0,
  math.sqrt(sum((l-sum(len_types)/V)**2 for l in len_types)/V) if V else 0.0,
  wmean,math.sqrt(wvar),cap_types,cap_types/V if V else 0.0,
  cap_tok,cap_tok/N if N else 0.0,one_types,one_types/V if V else 0.0,
  one_tok,one_tok/N if N else 0.0,
  smallest_huff if smallest_huff is not None else -1,
  Bpm0-huff_total,(Bpm0-huff_total)/N if N else 0.0,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N,
  Bdmc0/N if N else 0.0,len(states0),Brans0/N if N else 0.0,E0,
  Btans0/N if N else 0.0,Et0,Bgol0/N if N else 0.0,m_star0))
 totals=(huff_total,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Bgol0,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
 comp_rows=[tuple(r12(v) for v in (Bpm0-Tx,Bpm0/Tx if Tx else 0.0,Tx-Bpm0)) for Tx in totals]
 def sym_row(v):
  l=pm_len0[v]
  return (v,freq[v],r12(ps[v]),l,pm_code0[v],l*freq[v],
   r12(l*freq[v]/Bpm0) if Bpm0 else 0.0)
 len_dist=[]
 for l in sorted(set(len_types)):
  tc=sum(1 for v in freq if pm_len0[v]==l)
  tk=sum(freq[v] for v in freq if pm_len0[v]==l)
  len_dist.append((l,tc,r12(tc/V) if V else 0.0,tk,r12(tk/N) if N else 0.0))
 dist=(stats(lens_tok),len_dist,
  [sym_row(v) for v in sorted(freq,key=lambda v:(-freq[v],v))[:10]],
  [sym_row(v) for v in sorted(freq,key=lambda v:(freq[v],v))[:10]],
  profile,pmdec_ok)
 cw_top=[(i+1,x[i],freq[x[i]],pm_len0[x[i]],pm_code0[x[i]]) for i in range(min(10,N))]
 cw_bot=[(i+1,x[i],freq[x[i]],pm_len0[x[i]],pm_code0[x[i]]) for i in range(max(0,N-10),N)]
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
  out=packmerge(seq,**kw)
  fv,Luv,B2,ok2,kv=out[0],out[1],out[2],out[5],out[6]
  n=len(seq)
  return tuple(r12(v) for v in (Luv,B2/n if n else 0.0,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,
   1-kv,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,L=6),var_row(x,L=8),var_row(x,L=9),var_row(x,L=11),
  var_row(x,L=12),var_row(x,L=16),
  var_row(x,kind_desc=True),var_row(x,key_desc=True),
  var_row(x,init_fdesc=True),var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Bpm0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Bpm0/(2*N) if N else 0.0))]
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
  out=packmerge(seq2); B2=out[2]
  n2=len(seq2)
  sens.append(tuple(r12(v) for v in (B2/n2 if n2 else 0.0,
   (B2/n2-base) if n2 else 0.0,(B2/n2)/base if n2 and base else 0.0,out[1])))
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
 ent_comps=[(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   r12(ib/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib/sum(ideal) if ideal else 0.0)),r12(ib/(k*obs)) if obs else 0.0,r12(sum(pm_len0[v] for v in ids_k)/len(ids_k)) if ids_k else 0.0,r12(sum(lens_tok[i] for i in range(N) if x[i] in ids_k)/(k*obs)) if obs else 0.0))
  _cum_cov[0]+=ib/sum(ideal) if ideal else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(ideal[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib_g/sum(ideal) if ideal else 0.0)),r12(ib_g/gttok) if gttok else 0.0,r12(sum(pm_len0[v] for v in ids_g)/len(ids_g)) if ids_g else 0.0,r12(sum(lens_tok[i] for i in range(N) if x[i] in ids_g)/gttok) if gttok else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   out=packmerge(seq2); B2=out[2]
   return Hb2,B2/N2 if N2 else 0.0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(pm_len0[v],pm_code0[v],f*pm_len0[v],r12(f*pm_len0[v]/Bpm0) if Bpm0 else 0.0),r12(term),r12(term/H) if H else 0.0,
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 1, 10, 2176, 6.112359550562, 0.048473778839, 1.007993847619, 0.992069547212, 1.0, 0.0, 4, 8, 7.0, 7.0, 0.92736184955, 6.112359550562, 1.113635631686, 0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0, 8, 0.0, 0.0, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14, 6.134831460674, 269, 6.095505617978, 2158, 6.193820224719, 19), [(0.0, 1.0, 0.0), (-146, 0.937123169681, 146), (-316, 0.873194221509, 316), (-672, 0.76404494382, 672), (17.256665266521, 1.007993847619, -17.256665266521), (15.256665266521, 1.007060841064, -15.256665266521), (-29, 0.986848072562, 29), (6, 1.002764976959, -6), (-8, 0.996336996337, 8), (-419.102569979442, 0.838502502819, 419.102569979442), (-432, 0.834355828221, 432), (-60.674056797218, 0.972873089571, 60.674056797218), (-195.530094313088, 0.9175510803, 195.530094313088), (39.198425932584, 1.018344438907, -39.198425932584), (-644, 0.771631205674, 644)], ((6.112359550562, 6.0, 1.113635631686, 4, 8), [(4, 1, 0.01, 23, 0.064606741573), (5, 8, 0.08, 102, 0.286516853933), (6, 13, 0.13, 75, 0.210674157303), (7, 46, 0.46, 124, 0.348314606742), (8, 32, 0.32, 32, 0.089887640449)], [('errors', 23, 0.064606741573, 4, '0000', 92, 0.042279411765), ('append', 16, 0.044943820225, 5, '00011', 80, 0.036764705882), ('rel', 16, 0.044943820225, 5, '00101', 80, 0.036764705882), ('root', 15, 0.042134831461, 5, '00110', 75, 0.034466911765), ('str', 13, 0.036516853933, 5, '01000', 65, 0.029871323529), ('warnings', 13, 0.036516853933, 5, '01001', 65, 0.029871323529), ('REQUIRED', 11, 0.030898876404, 5, '00010', 55, 0.025275735294), ('ok', 9, 0.025280898876, 5, '00100', 45, 0.020680147059), ('sorted', 9, 0.025280898876, 5, '00111', 45, 0.020680147059), ('Path', 8, 0.022471910112, 6, '010101', 48, 0.022058823529)], [('ArgumentParser', 1, 0.002808988764, 8, '11100000', 8, 0.003676470588), ('JSONDecodeError', 1, 0.002808988764, 8, '11100001', 8, 0.003676470588), ('OSError', 1, 0.002808988764, 8, '11100010', 8, 0.003676470588), ('TemporaryDirectory', 1, 0.002808988764, 8, '11100011', 8, 0.003676470588), ('__doc__', 1, 0.002808988764, 8, '11100100', 8, 0.003676470588), ('__file__', 1, 0.002808988764, 8, '11100101', 8, 0.003676470588), ('__name__', 1, 0.002808988764, 8, '11100110', 8, 0.003676470588), ('action', 1, 0.002808988764, 8, '11100111', 8, 0.003676470588), ('any', 1, 0.002808988764, 8, '11101000', 8, 0.003676470588), ('argparse', 1, 0.002808988764, 8, '11101001', 8, 0.003676470588)], [(4, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (5, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (6, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (7, True, 2224, 6.247191011236, 0.134831460674, 1.022058823529, 0.0, 86), (8, True, 2176, 6.112359550562, 0.0, 1.0, 0.0, 32), (9, True, 2176, 6.112359550562, 0.0, 1.0, 0.0, 0), (10, True, 2176, 6.112359550562, 0.0, 1.0, 0.0, 0), (11, True, 2176, 6.112359550562, 0.0, 1.0, 0.0, 0), (12, True, 2176, 6.112359550562, 0.0, 1.0, 0.0, 0), (16, True, 2176, 6.112359550562, 0.0, 1.0, 0.0, 0)], True), [(1, 'EXPECTED_SUBSCRIBE', 4, 7, '1000010'), (2, 'EXPECTED_PUBLISH', 5, 6, '010100'), (3, 'EXPECTED_SUBSCRIBE', 4, 7, '1000010'), (4, 'ROS2_ARTIFACT_NAMES', 2, 7, '1000011'), (5, 'ROS2_ARTIFACT_SUFFIXES', 2, 7, '1000100'), (6, 'REQUIRED', 11, 5, '00010'), (7, 'read', 6, 6, '011110'), (8, 'root', 15, 5, '00110'), (9, 'Path', 8, 6, '010101'), (10, 'rel', 16, 5, '00101')], [(347, 'errors', 23, 4, '0000'), (348, 'error', 2, 7, '1010000'), (349, 'errors', 23, 4, '0000'), (350, 'print', 7, 6, '011100'), (351, 'error', 2, 7, '1010000'), (352, 'print', 7, 6, '011100'), (353, '__name__', 1, 8, '11100110'), (354, 'exit', 1, 8, '11110000'), (355, 'sys', 1, 8, '11111011'), (356, 'main', 5, 6, '011010')], (), (), [(1, 7, 7.0, 0.0, 0.0), (2, 13, 6.5, -0.5, 0.928571428571), (4, 27, 6.75, 0.25, 1.038461538462), (8, 50, 6.25, -0.5, 0.925925925926), (16, 95, 5.9375, -0.3125, 0.95), (32, 181, 5.65625, -0.28125, 0.952631578947), (64, 363, 5.671875, 0.015625, 1.002762430939), (128, 749, 5.8515625, 0.1796875, 1.031680440771), (256, 1526, 5.9609375, 0.109375, 1.018691588785), (356, 2176, 6.112359550562, 0.151422050562, 1.025402388561)], [(7, 6.247191011236, 0.134831460674, 1.022058823529, 0.0, 1), (8, 6.112359550562, 0.0, 1.0, 0.0, 1), (9, 6.112359550562, 0.0, 1.0, 0.0, 1), (11, 6.112359550562, 0.0, 1.0, 0.0, 1), (12, 6.112359550562, 0.0, 1.0, 0.0, 1), (16, 6.112359550562, 0.0, 1.0, 0.0, 1), (10, 6.112359550562, 0.0, 1.0, 0.0, 1), (10, 6.112359550562, 0.0, 1.0, 0.0, 1), (10, 6.112359550562, 0.0, 1.0, 0.0, 1), (10, 6.112359550562, 0.0, 1.0, 0.0, 1), (10, 5.662921348315, -0.449438202247, 0.926470588235, 0.0, 1), (10, 5.728395061728, -0.383964488833, 0.93718228032, 0.0, 1), (10, 5.662921348315, -0.449438202247, 0.926470588235, 0.0, 1), (10, 4.14606741573, -1.966292134831, 0.678308823529, 0.0, 1), (10, 5.61797752809, -0.494382022472, 0.919117647059, 0.0, 1), (10, 6.10393258427, -0.008426966292, 0.998621323529, 0.0, 1)], 0.5979897507806657, [], [(6.12324929972, 0.010889749158, 1.001781594991, 10), (6.101408450704, -0.010951099858, 0.998208367854, 10)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.293229025659, 13.169796430639, 4.225082533188, 1495.811615648362, 4.252341130177, 186.456591570625, 5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.129934452996, 1.021427589154, 0.081460674157, 1.013327205882, 1.739728140262), (12.936114228277, 3.133304405007, 12.887640449438, 3.108455882353, 173.205192538823), (0.031619846254, 1.005214452819, -0.016853932584, 0.997242647059, 0.423366821124), (2151.936114228277, 355.877416105537, 2151.887640449438, 353.055147058824, 28812.864699464484), (0.070945688951, 1.011699707353, 0.022471910112, 1.003676470588, 0.949911348779), (262.936114228277, 44.360993944573, 262.887640449438, 44.009191176471, 3520.523975489461), (1.225728188893, 1.202135764926, 1.177254410055, 1.192602283998, 16.411611957897), (7.936114228277, 2.308750614216, 7.887640449438, 2.290441176471, 106.25881687981), (1.261956924906, 1.208110273249, 1.213483146067, 1.198529411765, 16.896688472049), (-5.148155434645, 0.151013784156, -5.196629213483, 0.149816176471, -68.930069535741), (0.218906522651, 1.036100040616, 0.170432743812, 1.02788329816, 2.93099965992), (0.597715616797, 1.098569735529, 0.549241837958, 1.089857580107, 8.002978843865), (-4.061076782959, 0.330284748783, -4.109550561798, 0.327665441176, -54.374874378416), (-0.061634159174, 0.989835864082, -0.110107938013, 0.981986017494, -0.825236714702), (-5.178731710099, 0.145971427389, -5.227205488937, 0.144813807876, -69.339463700301), (1.857462542883, 1.306315556197, 1.808988764045, 1.295955882353, 24.870077033685), (-1.183196576925, 0.804878155449, -1.231670355764, 0.798495107237, -15.842144503458), (0.048473778839, 1.007993847619, 0.0, 1.0, 0.649028761547), (-6.015411992885, 0.007993847619, -6.063885771723, 0.007930452788, -80.542006203878), (0.458586138389, 1.075625787763, 0.410112359551, 1.067095588235, 6.140135978523), (0.936114228277, 1.154375307108, 0.887640449438, 1.145220588235, 12.533890957192), (-0.0, 1.0, -0.048473778839, 0.992069547212, -0.0), (0.005617977528, 1.000926464933, -0.04285580131, 0.992988664859, 0.075220646808), (0.478011526451, 1.078829243235, 0.429537747613, 1.070273638856, 6.400227843829), (-0.552504742093, 0.908886024095, -0.600978520932, 0.901678146392, -7.397638003508), (0.209358937095, 1.034525541044, 0.160885158256, 1.026321285082, 2.803164410067), (-0.200160245632, 0.96699142214, -0.248634024471, 0.95932274232, -2.68000059922), (0.185427390534, 1.030578971556, 0.136953611695, 1.022406013678, 2.48273834883), (0.105689165948, 1.017429280486, 0.05721538711, 1.009360605612, 1.415101321329), (0.0, 1.0, -0.048473778839, 0.992069547212, 0.0), (0.132422115864, 1.021837831524, 0.083948337025, 1.013734194844, 1.773036142836), (-0.386176480156, 0.936315343875, -0.434650258995, 0.928889939245, -5.170623142241), (0.323094682086, 1.05328178898, 0.274620903248, 1.04492878748, 4.326003592074), (-0.179917979484, 0.970329589597, -0.228391758322, 0.962634436598, -2.408971328464), (0.068375938267, 1.011275927819, 0.019902159428, 1.003256051818, 0.915504249847), (-0.03606102124, 0.994053149647, -0.084534800078, 0.986169858075, -0.482830934911), (-0.165055669796, 0.972780544356, -0.213529448634, 0.965065954176, -2.209975774957), (0.194371837518, 1.03205400709, 0.14589805868, 1.023869351512, 2.602498010404), (0.20059945091, 1.033081007536, 0.152125672072, 1.024888207379, 2.685881239524), (0.182542676731, 1.030103251216, 0.134068897892, 1.021934066015, 2.444114122042), (0.286619376895, 1.047266618747, 0.238145598057, 1.03896132027, 3.837625695358), (0.23295597089, 1.038416945777, 0.184482192052, 1.030181829214, 3.119111587846), (0.300947414782, 1.049629466338, 0.252473635944, 1.04130542941, 4.029467736727), (-5.989199129604, 0.012316630776, -6.037672908443, 0.012218954317, -80.191034965426), (0.283846761709, 1.046809384674, 0.23537298287, 1.038507712271, 3.80050238779), (-6.032763373653, 0.005132418261, -6.081237152492, 0.005091715861, -80.774328614906), (-4.652313128904, 0.232783514723, -4.700786907743, 0.230937436049, -62.291100482196), (-0.529216437397, 0.912726516079, -0.577690216235, 0.905488181535, -7.085824484574), (-5.970677946048, 0.015370973198, -6.019151724886, 0.015249074421, -79.94304974302)], [(55.363120125424, 1.827578215845, 53.077203929033, 1.767192710027), (53.768917226873, 1.803747774434, 51.483001030483, 1.744149656672), (64.253372458864, 1.960471361098, 61.967456262473, 1.895694896948), (114.682513718101, 2.71429554325, 112.396597521711, 2.624611770541), (80.511444023072, 2.203500038451, 78.225527826681, 2.130693598082), (54.102250560206, 1.808730503093, 51.816334363816, 1.748967749646), (54.102250560206, 1.808730503093, 51.816334363816, 1.748967749646), (65.012362919757, 1.971816891662, 62.726446723367, 1.906665556769), (74.026225872756, 2.106557791445, 71.740309676365, 2.036954446063), (48.870747454563, 1.730529021736, 46.584831258173, 1.673350144572), (42.978793770083, 1.642455002298, 40.692877573692, 1.588186202617), (-50.046486925309, 0.251895805996, -52.3324031217, 0.243572848584), (-61.597760039762, 0.079225227222, -63.883676236152, 0.076607525075), (-66.616850563389, 0.004198928645, -68.90276675978, 0.004060190709)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.117647058824, 0.117647058824, 8.0, 8.0, 8.0), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.147977941176, 0.265625, 7.0, 7.0, 7.0), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.135110294118, 0.400735294118, 7.0, 7.0, 7.0), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.126838235294, 0.527573529412, 6.9, 6.9, 6.9), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.096507352941, 0.624080882353, 6.0, 6.0, 6.0), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.016544117647, 0.640625, 6.0, 6.0, 6.0), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.038602941176, 0.679227941176, 6.0, 6.0, 6.0), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.044117647059, 0.723345588235, 6.0, 6.0, 6.0), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.041360294118, 0.764705882353, 5.0, 5.0, 5.0), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.764705882353, 0.0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.235294117647, 1.0, 4.785046728972, 4.857142857143, 4.785046728972)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (6, '010100', 30, 0.013786764706), 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.000316505776, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, -0.021191459394), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (7, '1000010', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('Path', 8, 0.022471910112, 5.475733430966, (6, '010101', 48, 0.022058823529), 0.085291891892, 0.020292300035, 6.112676056338, 0.000316505776, 1.000051781276, 6.065282957646, 0.001397185922, 0.000316505776, 6.091954022989, -0.020405527573, 0.996661595673, 6.044616580071, -0.019269191652, -0.020405527573), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (5, '00010', 55, 0.025275735294), 0.107436488872, 0.025560852487, 6.115492957746, 0.003133407185, 1.000512634631, 6.066651834577, 0.002766062854, 0.003133407185, 6.101449275362, -0.010910275199, 0.998215046888, 6.052006120113, -0.01187965161, -0.010910275199), ('_', 3, 0.008426966292, 6.890770930245, (7, '1000101', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('append', 16, 0.044943820225, 4.475733430966, (5, '00011', 80, 0.036764705882), 0.139431101511, 0.033172880603, 6.115492957746, 0.003133407185, 1.000512634631, 6.0682354239, 0.004349652177, 0.003133407185, 6.117647058824, 0.005287508262, 1.000865051903, 6.072279857636, 0.008394085913, 0.005287508262), ('args', 4, 0.011235955056, 6.475733430966, (7, '1000111', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('artifacts', 4, 0.011235955056, 6.475733430966, (7, '1001000', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('base', 5, 0.01404494382, 6.153805336079, (6, '010110', 30, 0.013786764706), 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.000316505776, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, -0.021191459394), ('bool', 3, 0.008426966292, 6.890770930245, (7, '1001001', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('check', 5, 0.01404494382, 6.153805336079, (6, '010111', 30, 0.013786764706), 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.000316505776, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, -0.021191459394), ('documented', 3, 0.008426966292, 6.890770930245, (7, '1001101', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('dst', 3, 0.008426966292, 6.890770930245, (7, '1001110', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('errors', 23, 0.064606741573, 3.952171474909, (4, '0000', 92, 0.042279411765), 0.176986066975, 0.04210780525, 6.118309859155, 0.005950308593, 1.000973487987, 6.069750320557, 0.005864548834, 0.005950308593, 6.162162162162, 0.0498026116, 1.008147853736, 6.113384848449, 0.049499076726, 0.0498026116), ('failures', 5, 0.01404494382, 6.153805336079, (6, '011000', 30, 0.013786764706), 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.000316505776, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, -0.021191459394), ('findall', 3, 0.008426966292, 6.890770930245, (7, '1010010', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('list', 7, 0.019662921348, 5.668378508909, (6, '011001', 42, 0.019301470588), 0.077256022676, 0.018380438714, 6.112676056338, 0.000316505776, 1.000051781276, 6.064700405264, 0.000814633541, 0.000316505776, 6.091690544413, -0.020669006149, 0.996618489803, 6.043168377395, -0.020717394328, -0.020669006149), ('main', 5, 0.01404494382, 6.153805336079, (6, '011010', 30, 0.013786764706), 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.000316505776, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, -0.021191459394), ('missing', 4, 0.011235955056, 6.475733430966, (7, '1011000', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('name', 4, 0.011235955056, 6.475733430966, (7, '1011001', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('needle', 3, 0.008426966292, 6.890770930245, (7, '1011010', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('ok', 9, 0.025280898876, 5.305808429524, (5, '00100', 45, 0.020680147059), 0.092975717364, 0.022120404542, 6.115492957746, 0.003133407185, 1.000512634631, 6.065792280089, 0.001906508366, 0.003133407185, 6.095100864553, -0.017258686008, 0.997176428208, 6.046606141692, -0.017279630031, -0.017258686008), ('parser', 4, 0.011235955056, 6.475733430966, (7, '1011100', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('path', 8, 0.022471910112, 5.475733430966, (6, '011011', 48, 0.022058823529), 0.085291891892, 0.020292300035, 6.112676056338, 0.000316505776, 1.000051781276, 6.065282957646, 0.001397185922, 0.000316505776, 6.091954022989, -0.020405527573, 0.996661595673, 6.044616580071, -0.019269191652, -0.020405527573), ('print', 7, 0.019662921348, 5.668378508909, (6, '011100', 42, 0.019301470588), 0.077256022676, 0.018380438714, 6.112676056338, 0.000316505776, 1.000051781276, 6.064700405264, 0.000814633541, 0.000316505776, 6.091690544413, -0.020669006149, 0.996618489803, 6.043168377395, -0.020717394328, -0.020669006149), ('published', 3, 0.008426966292, 6.890770930245, (7, '1011111', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (7, '1100000', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('re', 5, 0.01404494382, 6.153805336079, (6, '011101', 30, 0.013786764706), 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.000316505776, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, -0.021191459394), ('read', 6, 0.016853932584, 5.890770930245, (6, '011110', 36, 0.016544117647), 0.068817493173, 0.016372778094, 6.112676056338, 0.000316505776, 1.000051781276, 6.064019912531, 0.000134140808, 0.000316505776, 6.091428571429, -0.020930979133, 0.996575630252, 6.042331135586, -0.021554636137, -0.020930979133), ('read_text', 3, 0.008426966292, 6.890770930245, (7, '1100001', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('rel', 16, 0.044943820225, 4.475733430966, (5, '00101', 80, 0.036764705882), 0.139431101511, 0.033172880603, 6.115492957746, 0.003133407185, 1.000512634631, 6.0682354239, 0.004349652177, 0.003133407185, 6.117647058824, 0.005287508262, 1.000865051903, 6.072279857636, 0.008394085913, 0.005287508262), ('replace', 3, 0.008426966292, 6.890770930245, (7, '1100010', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('root', 15, 0.042134831461, 4.568842835358, (5, '00110', 75, 0.034466911765), 0.133435977377, 0.031746545051, 6.115492957746, 0.003133407185, 1.000512634631, 6.067964294208, 0.004078522485, 0.003133407185, 6.114369501466, 0.002009950904, 1.00032883388, 6.067544621821, 0.003658850097, 0.002009950904), ('s', 5, 0.01404494382, 6.153805336079, (6, '011111', 30, 0.013786764706), 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.000316505776, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, -0.021191459394), ('sdf', 4, 0.011235955056, 6.475733430966, (7, '1100100', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('self_test', 3, 0.008426966292, 6.890770930245, (7, '1100110', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('set', 3, 0.008426966292, 6.890770930245, (7, '1100111', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('shutil', 3, 0.008426966292, 6.890770930245, (7, '1101000', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('sorted', 9, 0.025280898876, 5.305808429524, (5, '00111', 45, 0.020680147059), 0.092975717364, 0.022120404542, 6.115492957746, 0.003133407185, 1.000512634631, 6.065792280089, 0.001906508366, 0.003133407185, 6.095100864553, -0.017258686008, 0.997176428208, 6.046606141692, -0.017279630031, -0.017258686008), ('str', 13, 0.036516853933, 4.775293712825, (5, '01000', 65, 0.029871323529), 0.120870106332, 0.028756924118, 6.115492957746, 0.003133407185, 1.000512634631, 6.067360847171, 0.003475075448, 0.003133407185, 6.107871720117, -0.004487830445, 0.99926577774, 6.05905587301, -0.004829898713, -0.004487830445), ('subscribed', 3, 0.008426966292, 6.890770930245, (7, '1101001', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('target', 3, 0.008426966292, 6.890770930245, (7, '1101011', 21, 0.009650735294), 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, -0.002500395632, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, -0.018875131298), ('tmp', 4, 0.011235955056, 6.475733430966, (7, '1101101', 28, 0.012867647059), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653), ('warnings', 13, 0.036516853933, 4.775293712825, (5, '01001', 65, 0.029871323529), 0.120870106332, 0.028756924118, 6.115492957746, 0.003133407185, 1.000512634631, 6.067360847171, 0.003475075448, 0.003133407185, 6.107871720117, -0.004487830445, 0.99926577774, 6.05905587301, -0.004829898713, -0.004487830445), ('work', 4, 0.011235955056, 6.475733430966, (6, '100000', 24, 0.011029411765), 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, -0.002500395632, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, -0.021450459653)], (45, (-0.01604872058, -0.018875131298, -0.021450459653, 0.0498026116), (-0.000559863551, -0.002500395632, -0.002500395632, 0.005950308593)), ((0, 39, 2, 3, 1, 0), ([], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'subscribed', 'target', 'tmp', 'work'], ['str', 'warnings'], ['append', 'rel', 'root'], ['errors'], []), [('errors', 23, 3.952171474909, 4, 0.0498026116, 0.005950308593), ('append', 16, 4.475733430966, 5, 0.005287508262, 0.003133407185), ('rel', 16, 4.475733430966, 5, 0.005287508262, 0.003133407185), ('root', 15, 4.568842835358, 5, 0.002009950904, 0.003133407185), ('str', 13, 4.775293712825, 5, -0.004487830445, 0.003133407185), ('warnings', 13, 4.775293712825, 5, -0.004487830445, 0.003133407185), ('REQUIRED', 11, 5.016301812329, 5, -0.010910275199, 0.003133407185), ('ok', 9, 5.305808429524, 5, -0.017258686008, 0.003133407185), ('sorted', 9, 5.305808429524, 5, -0.017258686008, 0.003133407185), ('Path', 8, 5.475733430966, 6, -0.020405527573, 0.000316505776)], [('_', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('bool', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('documented', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('dst', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('findall', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('needle', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('published', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('read_text', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('replace', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632), ('self_test', 3, 6.890770930245, 7, -0.018875131298, -0.002500395632)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-package-merge inventory")
 if any("identifier-package-merge" in t for t in md_texts): p.append("md identifier-package-merge anchor divergence")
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
  self.assertTrue(problems(src,["identifier-package-merge"]))
if __name__=="__main__": unittest.main()
