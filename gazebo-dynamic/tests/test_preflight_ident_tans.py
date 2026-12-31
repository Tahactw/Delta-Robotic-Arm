import ast,collections,math,os,unittest
# Distinct case-sensitively; tANS/FSE state-table profile.
# End-state variants use L+L//2 and 2L-1 at primary L=4096; 2R charge = 24.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 4096, 12, 6.746667735492, 0.001583932986, 1.00023482777, 0.999765227361, 6.797370363935, 0.031885173659, 0.004182595706, 0.001583932986, 0.001652570887, 0.00040412467, 0.002271391887, 0.22705078125, 0, 5549, 4096, 4849, 4861, 6.770194986072, 0.025111183566, 1.003722886817, 0.996290921662, 6.75348189415, 4096, 1, 1.0, 0, 0.0, 660, 3, 609, 9.318920517785, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605), [(-883, 0.846274373259, 883), (-883, 0.846274373259, 883), (-9.0, 0.998151950719, 9.0), (18.029829800603, 1.003722886817, -18.029829800603), (16.029829800603, 1.003308550773, -16.029829800603), (-1403, 0.776021711367, 1403), (384.442640524726, 1.085879082887, -384.442640524726), (4.230876850457, 1.00087112991, -4.230876850457), (-57.244506464374, 0.98836078475, 57.244506464374), (-791, 0.860049539986, 791), (-1740.417244099215, 0.736357030658, 1740.417244099215), (-11, 0.997742200328, 11)], ((6.75348189415, 7.0, 1.480310089129, 4, 10), [5.0, 5.0, 6.0, 6.0, 7.0, 7.0, 8.0, 8.0, 9.0], [(4, 58), (5, 102), (6, 145), (7, 154), (8, 183), (9, 65), (10, 11)], [('checks', 43, 236, 0.0576171875, 0.059888579387, (4, 5, 4.084745762712)), ('Check', 33, 181, 0.044189453125, 0.045961002786, (4, 5, 4.414364640884)), ('root', 23, 127, 0.031005859375, 0.032033426184, (5, 6, 5.007874015748)), ('append', 22, 121, 0.029541015625, 0.030640668524, (5, 6, 5.057851239669)), ('str', 21, 116, 0.0283203125, 0.029247910864, (5, 6, 5.103448275862)), ('FAIL', 19, 105, 0.025634765625, 0.026462395543, (5, 6, 5.219047619048)), ('WARN', 14, 78, 0.01904296875, 0.019498607242, (5, 6, 5.641025641026)), ('PASS', 13, 72, 0.017578125, 0.018105849582, (5, 6, 5.777777777778)), ('group', 13, 72, 0.017578125, 0.018105849582, (5, 6, 5.777777777778)), ('Path', 12, 67, 0.016357421875, 0.016713091922, (5, 6, 5.910447761194))], [('ImportError', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('Iterable', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('ModuleNotFoundError', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('ParseError', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('SystemExit', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('X_OK', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('__class__', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('__file__', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('access', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857)), ('allow_unbuilt_plugin', 1, 7, 0.001708984375, 0.00139275766, (9, 10, 9.142857142857))], 'checks', 'file', True, 4096, 4849, [(0, 0, 'ArgumentParser'), (1, 2481, 'list'), (2, 866, 'append'), (3, 3347, 'root'), (4, 1732, 'detail'), (5, 117, 'Check'), (6, 2598, 'matched'), (7, 983, 'args'), (8, 3464, 's'), (9, 1849, 'errors')], [(4086, 3862, 'text'), (4087, 2247, 'is_file'), (4088, 632, 'WARN'), (4089, 3113, 'rel'), (4090, 1498, 'checks'), (4091, 3979, 'visual'), (4092, 2364, 'len'), (4093, 749, 'action'), (4094, 3230, 'rgb'), (4095, 1615, 'colour')], True, [(4, 322, 0.07861328125), (5, 599, 0.146240234375), (6, 846, 0.20654296875), (7, 905, 0.220947265625), (8, 961, 0.234619140625), (9, 402, 0.09814453125), (10, 61, 0.014892578125)], (6.74072265625, 7.0, 1.48088796513, 4, 10), 6.690343743801, 5.421677614957, [('checks', (17.289361702128, 5, 33)), ('Check', (22.572222222222, 5, 33)), ('root', (32.246031746032, 5, 38)), ('append', (33.858333333333, 5, 38)), ('str', (35.286956521739, 33, 71)), ('FAIL', (38.701923076923, 33, 71)), ('WARN', (52.272727272727, 33, 71)), ('PASS', (56.69014084507, 33, 71)), ('group', (57.225352112676, 33, 71)), ('Path', (60.984848484848, 33, 104))], [4265, 4672, 4677, 5697, 6059, 6573, 6898]), ([(718, 'main', 12, 4, 2385, 8, 0, 4096, 6481), (717, 'SystemExit', 7, 5, 1075, 9, 337, 6481, 5171), (716, '__name__', 12, 8, 3497, 8, 51, 5171, 7593), (715, 'failed', 28, 1, 293, 8, 169, 7593, 4389), (714, 'args', 39, 29, 3228, 6, 37, 4389, 7324), (713, 'strict', 23, 5, 1035, 8, 156, 7324, 5131), (712, 'checks', 236, 84, 1460, 4, 11, 5131, 5556), (711, 'root', 127, 46, 1545, 5, 20, 5556, 5641), (710, 'render_text', 12, 10, 3881, 8, 9, 5641, 7977), (709, 'print', 17, 14, 3734, 8, 41, 7977, 7830)], [(10, 'Check', 181, 28, 634, 5, 19, 6707, 4730), (9, 'dataclass', 7, 2, 2979, 9, 122, 4730, 7075), (8, 'COLOUR_MIN_COUNT', 12, 1, 2242, 9, 419, 7075, 6338), (7, 'COLOUR_GROUPS', 12, 0, 71, 9, 194, 6338, 4167), (6, 'TOOLS', 12, 4, 2721, 8, 71, 4167, 6817), (5, 'REQUIRED_MODULES', 12, 1, 304, 9, 161, 6817, 4400), (4, 'REQUIRED_FILES', 12, 5, 2404, 8, 48, 4400, 6500), (3, 'FAIL', 105, 98, 3827, 5, 4, 6500, 7923), (2, 'WARN', 78, 45, 2234, 6, 51, 7923, 6330), (1, 'PASS', 72, 26, 1453, 6, 58, 6330, 5549)]), (), (), (), [(1, 5.830074998558, 5.830074998558, 6, 0.0, 0.0), (2, 11.544672779695, 5.772336389848, 12, -0.05773860871, 0.990096420934), (4, 25.245464761308, 6.311366190327, 25, 0.539029800479, 1.09338156408), (8, 58.905614758424, 7.363201844803, 60, 1.051835654476, 1.16665736431), (16, 106.981101849942, 6.686318865621, 108, -0.676882979182, 0.908072195568), (32, 214.88831989793, 6.71525999681, 217, 0.028941131189, 1.004328410261), (64, 441.182351918366, 6.893474248724, 445, 0.178214251914, 1.026538697236), (128, 865.812877047995, 6.764163101937, 870, -0.129311146787, 0.981241513042), (256, 1698.929693018944, 6.636444113355, 1702, -0.127718988582, 0.981118286674), (718, 4844.107434083528, 6.746667735492, 4849, 0.110223622137, 1.016608837542)], [(6.952160930041, 6.965181058496, 4993, 259, 256, 0.194986072423, 1.028800658301), (6.760422455951, 6.777158774373, 4856, 1055, 1024, 0.006963788301, 1.001028594939), (6.745198506444, 6.764623955432, 4843, 21354, 16384, -0.005571030641, 0.999177124049), (6.745088038833, 6.766016713092, 4842, 127456, 65536, -0.004178272981, 0.999382843036), (6.745353734958, 6.761838440111, 4843, 7895, 4096, -0.008356545961, 0.998765686073), (6.746667735492, 6.844011142061, 4902, 4494, 4096, 0.073816155989, 1.010903106357), (6.746667735492, 6.763231197772, 4844, 5030, 4096, -0.006963788301, 0.998971405061), (6.746667735492, 6.764623955432, 4845, 5296, 4096, -0.005571030641, 0.999177124049), (6.746667735492, 6.761838440111, 4843, 5976, 4096, -0.008356545961, 0.998765686073), (6.746667735492, 6.763231197772, 4844, 8166, 4096, -0.006963788301, 0.998971405061), (6.746667735492, 6.767409470752, 4847, 6656, 4096, -0.00278551532, 0.999588562024), (6.746667735492, 6.771587743733, 4850, 5549, 4096, 0.00139275766, 1.000205718988), (6.746667735492, 6.771587743733, 4850, 5549, 4096, 0.00139275766, 1.000205718988), (6.746667735492, 6.75348189415, 4849, 5549, 4096, -0.016713091922, 0.997531372146), (6.746667735492, 6.786908077994, 4849, 5549, 4096, 0.016713091922, 1.002468627854), (6.746667735492, 6.767409470752, 4847, 6656, 4096, -0.00278551532, 0.999588562024), (6.439749518357, 6.461002785515, 4627, 6538, 4096, -0.309192200557, 0.954330384695), (6.494995331889, 6.512555391433, 4397, 6670, 4096, -0.25763959464, 0.961945025931), (6.439749518357, 6.461002785515, 4627, 6538, 4096, -0.309192200557, 0.954330384695), (4.123518307897, 4.151810584958, 2969, 6684, 4096, -2.618384401114, 0.613248302818), (5.801733515765, 5.823119777159, 4169, 6398, 4096, -0.947075208914, 0.860111088253), (6.539012389558, 6.557103064067, 4696, 5815, 4096, -0.213091922006, 0.968524994857)], 0.6107434329284556, [], [(6.774687065369, 0.004492079296, 1.000663508112, 6.75228797383, 4859), (6.751743375174, -0.018451610898, 0.997274582056, 6.741029463912, 4829)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.040431517828, 1.005994220237, 0.015320334262, 1.002262908866, 0.695732914755), (598.254916197494, 89.69495675876, 598.229805013928, 89.362271137626, 10294.583507403117), (2.449090632172, 1.363092691489, 2.423979448606, 1.358036873915, 42.143185701419), (24.254916197494, 4.595939933093, 24.229805013928, 4.578893231845, 417.371012756938), (1.126782492759, 1.167052408206, 1.101671309192, 1.162723719399, 19.38932075997), (-5.870431991921, 0.129672489801, -5.895543175487, 0.129191524378, -101.016557873823), (0.104838908447, 1.015543010512, 0.079727724881, 1.011776281931, 1.804035150589), (0.019218597424, 1.002849274818, -0.005892586143, 0.999129628297, 0.330707614289), (-4.94424814791, 0.266984919287, -4.969359331476, 0.265994651306, -85.079075928864), (-0.510324248919, 0.924341303405, -0.535435432486, 0.9209128491, -8.781500083184), (-5.945361966623, 0.118563661965, -5.970473150189, 0.118123900054, -102.305929445858), (1.979150180781, 1.293421140305, 1.954038997214, 1.288623739971, 34.056597376985), (-1.472593310173, 0.781679019373, -1.497704493739, 0.778779710655, -25.339925161621), (0.037646002508, 1.005581250524, 0.012534818942, 1.001851470891, 0.647800638229), (-6.707437799998, 0.005581250524, -6.732548983565, 0.005560549229, -115.419492064818), (0.491684999722, 1.072895313701, 0.466573816156, 1.068915860934, 8.460761711998), (1.254916197494, 1.186049014992, 1.229805013928, 1.181649866283, 21.594205480175), (0.0, 1.0, -0.025111183566, 0.996290921662, 0.0), (0.00278551532, 1.000412969713, -0.022325668246, 0.996702359638, 0.047932276526), (0.435776669888, 1.06460656126, 0.410665486322, 1.060657852125, 7.498708656262), (-0.424755749412, 0.937027357725, -0.449866932978, 0.93355184985, -7.30906410325), (0.117028987895, 1.017350264477, 0.091917804329, 1.013576832649, 2.013798225568), (-0.149010983907, 0.977908208664, -0.174122167473, 0.974281070511, -2.564134411302), (0.152263316386, 1.022573969552, 0.12715213282, 1.018781162593, 2.620099531505), (0.121880812774, 1.018069577242, 0.096769629207, 1.014293477427, 2.097286910775), (0.0, 1.0, -0.025111183566, 0.996290921662, 0.0), (0.118854667432, 1.017620932654, 0.093743483865, 1.013846496897, 2.045213948088), (-0.288570643003, 0.957217634139, -0.313681826569, 0.953667238947, -4.965633380939), (0.228275469108, 1.03384323691, 0.203164285541, 1.030008631355, 3.928092884478), (-0.15750412887, 0.976649047887, -0.182615312437, 0.97302658006, -2.71028179379), (0.092653593457, 1.013736462907, 0.06754240989, 1.009976434952, 1.594354060915), (-0.014538473218, 0.99784458227, -0.039649656785, 0.994143498545, -0.250173500568), (-0.146929002471, 0.978216875168, -0.172040186038, 0.974588592147, -2.528308325846), (0.212411400053, 1.031491291476, 0.187300216487, 1.027665409471, 3.655108945308), (0.172801912976, 1.025618942334, 0.147690729409, 1.021814841332, 2.973521278643), (0.158849406816, 1.023550397811, 0.13373822325, 1.019753969202, 2.733430915973), (0.19707867481, 1.029218121017, 0.171967491244, 1.025400670379, 3.391268204292), (0.170808028319, 1.025323336718, 0.145696844753, 1.02152033214, 2.939211135014), (0.290845648221, 1.043119649323, 0.265734464655, 1.039250636828, 5.004780959279), (-6.686970240576, 0.008615691611, -6.712081424143, 0.008583735335, -115.067292703047), (0.232103237456, 1.03441072702, 0.20699205389, 1.0305740166, 3.99395992518), (-6.722930859202, 0.003284309573, -6.748042042769, 0.003272127812, -115.686091782503), (-5.324541704921, 0.210604069449, -5.349652888487, 0.209822922458, -91.623048529806), (-0.719959631908, 0.893261573468, -0.745070815474, 0.889948396316, -12.388840194979), (-6.658682846018, 0.012809471167, -6.683794029585, 0.012761959835, -114.580532063726)], [(82.884477207213, 1.772681749895, 81.001043738235, 1.742093876079), (82.131415982723, 1.765661416482, 80.247982513745, 1.735194679511), (83.17769237595, 1.775415217214, 81.294258906973, 1.744780177033), (200.55717355848, 2.869672983902, 198.673740089503, 2.820156371498), (144.275553475717, 2.344993548647, 142.392120006739, 2.30453035396), (66.731415982723, 1.622096549461, 64.847982513745, 1.594107044535), (66.731415982723, 1.622096549461, 64.847982513745, 1.594107044535), (106.674312918656, 1.994459970698, 104.790879449678, 1.960045282378), (98.764746985081, 1.920723880994, 96.881313516103, 1.887581519309), (89.051457875514, 1.830172773243, 87.168024406536, 1.798592883705), (76.208520857169, 1.710445854724, 74.325087388191, 1.680931870064), (-81.114733810244, 0.243816495264, -82.998167279222, 0.239609407223), (-100.81228135932, 0.060188196918, -102.695714828298, 0.059149641084), (-107.027636942068, 0.002246203559, -108.911070411046, 0.002207445)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.078723748763, 0.078723748763, 9.301129185911, 6.512195121951, 9.268292682927), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.170242647619, 0.248966396382, 8.415037499279, 12.0, 8.357142857143), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.122507664205, 0.371474060587, 7.91253715875, 17.0, 7.933333333333), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.11112543363, 0.482599494217, 7.476438043943, 23.0, 7.555555555556), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.059392944321, 0.541992438538, 7.192645077942, 28.0, 7.25), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.042809974301, 0.584802412839, 6.91253715875, 34.0, 6.866666666667), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.058217764706, 0.643020177545, 6.714597781138, 39.0, 6.809523809524), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.032244438798, 0.675264616342, 6.50814690367, 45.0, 6.708333333333), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.011809253835, 0.687073870177, 6.356143810225, 50.0, 6.111111111111), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.063919361433, 0.75099323161, 6.192645077942, 56.0, 6.18), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.24900676839, 1.0, 5.089517037538, 109.083333333333, 5.080168776371)], [('Check', 33, 0.045961002786, 4.443445914465, (181, 4.500154112917, 148.505085726254, 0.030656852216, 144, 4.363636363636), 0.14155814241, 0.030277641617, 6.772663877266, 0.002468891194, 1.000364670619, 6.748264499571, 0.003180697065, 6.750053799797, 0.003386064304, 4844, 0.002468891194, 6.810218978102, 0.04002399203, 1.005911793104, 6.788085771794, 0.043001969288, 6.789742713685, 0.043074978193, 4653, 0.04002399203), ('FAIL', 19, 0.026462395543, 5.239912520379, (105, 5.285754482334, 100.429335164344, 0.020732268334, 103, 5.421052631579), 0.096112230094, 0.020557289099, 6.765690376569, -0.004504609503, 0.999334641098, 6.747130562041, 0.002046759535, 6.74886584235, 0.002198106858, 4839, -0.004504609503, 6.77539341917, 0.005198433098, 1.000767840972, 6.747305510425, 0.002221707919, 6.749206494286, 0.002538758793, 4724, 0.005198433098), ('Optional', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.76429567643, -0.005899309643, 0.999128635194, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4838, -0.005899309643, 6.756643356643, -0.013551629429, 0.997998339862, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4819, -0.013551629429), ('PASS', 13, 0.018105849582, 5.787400315682, (72, 5.830074998558, 75.79097498125, 0.015646014464, 76, 5.846153846154), 0.072631981547, 0.015535136798, 6.767085076709, -0.003109909364, 0.999540647002, 6.746341431773, 0.001257629266, 6.748077420193, 0.001409684701, 4840, -0.003109909364, 6.763120567376, -0.007074418697, 0.998955064262, 6.736382627783, -0.008701174723, 6.737959935248, -0.008707800244, 4756, -0.007074418697), ('Path', 12, 0.016713091922, 5.902877533102, (67, 5.933910809542, 71.206929714507, 0.014699700757, 71, 5.916666666667), 0.068382667174, 0.014626257835, 6.767085076709, -0.003109909364, 0.999540647002, 6.746173559913, 0.001089757407, 6.747961119521, 0.001293384028, 4840, -0.003109909364, 6.762039660057, -0.008155326016, 0.998795407513, 6.735083262681, -0.010000539825, 6.736531448317, -0.010136287175, 4762, -0.008155326016), ('WARN', 14, 0.019498607242, 5.680485111765, (78, 5.714597781138, 80.004368935929, 0.016515812257, 80, 5.714285714286), 0.076774054808, 0.016421078134, 6.767085076709, -0.003109909364, 0.999540647002, 6.746496363775, 0.001412561269, 6.748284196889, 0.001616461397, 4840, -0.003109909364, 6.758522727273, -0.0116722588, 0.998275934619, 6.737846384011, -0.007237418495, 6.739415646231, -0.007252089261, 4746, -0.0116722588), ('action', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 30, 7.5), 0.028914625114, 0.006184502296, 6.765690376569, -0.004504609503, 0.999334641098, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4839, -0.004504609503, 6.754901960784, -0.015293025288, 0.997741124839, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4811, -0.015293025288), ('add_argument', 5, 0.006963788301, 7.165911938936, (28, 7.192645077942, 35.963225389712, 0.00742411804, 36, 7.2), 0.03458935694, 0.007398261487, 6.768479776848, -0.001715209224, 0.999746652906, 6.74428212096, -0.000801681546, 6.74602243003, -0.000645305462, 4841, -0.001715209224, 6.753155680224, -0.017039305848, 0.997483188315, 6.732050926176, -0.01303287633, 6.732764684151, -0.013903051342, 4803, -0.017039305848), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 31, 7.75), 0.028914625114, 0.006184502296, 6.768479776848, -0.001715209224, 0.999746652906, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4841, -0.001715209224, 6.754901960784, -0.015293025288, 0.997741124839, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4811, -0.015293025288), ('append', 22, 0.030640668524, 5.028408415186, (121, 5.081136762725, 111.785008779959, 0.023076492481, 111, 5.045454545455), 0.106795816915, 0.022842384166, 6.769874476987, -0.000320509085, 0.99995265881, 6.747433012532, 0.002349210026, 6.749167288518, 0.002499553026, 4842, -0.000320509085, 6.774425287356, 0.004230301284, 1.000624841868, 6.754449992292, 0.009366189786, 6.756285236933, 0.00961750144, 4703, 0.004230301284), ('arg', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 23, 7.666666666667), 0.022887983066, 0.004895473597, 6.767085076709, -0.003109909364, 0.999540647002, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4840, -0.003109909364, 6.756643356643, -0.013551629429, 0.997998339862, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4819, -0.013551629429), ('args', 7, 0.009749303621, 6.680485111765, (39, 6.714597781138, 47.002184467964, 0.009702960784, 47, 6.714285714286), 0.045144729721, 0.009655933062, 6.769874476987, -0.000320509085, 0.99995265881, 6.745024197634, -5.9604872e-05, 6.74676233477, 9.4599277e-05, 4842, -0.000320509085, 6.751054852321, -0.019140133752, 0.997172882939, 6.731585511038, -0.013498291468, 6.73274049909, -0.013927236402, 4788, -0.019140133752), ('argv', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.765690376569, -0.004504609503, 0.999334641098, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4839, -0.004504609503, 6.755244755245, -0.014950230828, 0.997791757718, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4818, -0.014950230828), ('attrib', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 23, 7.666666666667), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.753846153846, -0.016348832226, 0.997585175573, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4817, -0.016348832226), ('b', 7, 0.009749303621, 6.680485111765, (39, 6.714597781138, 47.002184467964, 0.009702960784, 48, 6.857142857143), 0.045144729721, 0.009655933062, 6.769874476987, -0.000320509085, 0.99995265881, 6.745024197634, -5.9604872e-05, 6.74676233477, 9.4599277e-05, 4842, -0.000320509085, 6.751054852321, -0.019140133752, 0.997172882939, 6.731585511038, -0.013498291468, 6.73274049909, -0.013927236402, 4788, -0.019140133752), ('base', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.753846153846, -0.016348832226, 0.997585175573, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4817, -0.016348832226), ('bool', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 30, 7.5), 0.028914625114, 0.006184502296, 6.769874476987, -0.000320509085, 0.99995265881, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4842, -0.000320509085, 6.756302521008, -0.013892465064, 0.997947996314, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4812, -0.013892465064), ('c', 6, 0.008356545961, 6.902877533102, (34, 6.91253715875, 41.475222952498, 0.00856199486, 41, 6.833333333333), 0.039983649859, 0.008552038056, 6.769874476987, -0.000320509085, 0.99995265881, 6.744687273059, -0.000396529447, 6.746473034256, -0.000194701237, 4842, -0.000320509085, 6.751404494382, -0.01879049169, 0.997224527251, 6.731647477201, -0.013436325305, 6.732561980006, -0.014105755486, 4795, -0.01879049169), ('cand', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 31, 7.75), 0.028914625114, 0.006184502296, 6.769874476987, -0.000320509085, 0.99995265881, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4842, -0.000320509085, 6.757703081232, -0.01249190484, 0.99815486779, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4813, -0.01249190484), ('candidates', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 31, 7.75), 0.028914625114, 0.006184502296, 6.769874476987, -0.000320509085, 0.99995265881, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4842, -0.000320509085, 6.754901960784, -0.015293025288, 0.997741124839, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4811, -0.015293025288), ('check', 10, 0.013927576602, 6.165911938936, (56, 6.192645077942, 61.926450779424, 0.012783872287, 64, 6.4), 0.059524853427, 0.012731674411, 6.772663877266, 0.002468891194, 1.000364670619, 6.745788837085, 0.000705034578, 6.747576020414, 0.000908284921, 4844, 0.002468891194, 6.757062146893, -0.01313283918, 0.998060197792, 6.733029712319, -0.012054090187, 6.734595879159, -0.012071856333, 4772, -0.01313283918), ('checks', 43, 0.059888579387, 4.061575279121, (236, 4.117356950638, 177.046348877441, 0.036548807244, 178, 4.139534883721), 0.168602488154, 0.03606211289, 6.776847977685, 0.006652991612, 1.000982688331, 6.748804313737, 0.003720511231, 6.750538001295, 0.003870265803, 4847, 0.006652991612, 6.85037037037, 0.080175384298, 1.011842404017, 6.826936892481, 0.081853089975, 6.828642532707, 0.081974797214, 4612, 0.080175384298), ('colour', 7, 0.009749303621, 6.680485111765, (39, 6.714597781138, 47.002184467964, 0.009702960784, 48, 6.857142857143), 0.045144729721, 0.009655933062, 6.775453277545, 0.005258291473, 1.000776682427, 6.745024197634, -5.9604872e-05, 6.74676233477, 9.4599277e-05, 4846, 0.005258291473, 6.753867791842, -0.01632719423, 0.99758837164, 6.731585511038, -0.013498291468, 6.73274049909, -0.013927236402, 4790, -0.01632719423), ('counts', 10, 0.013927576602, 6.165911938936, (56, 6.192645077942, 61.926450779424, 0.012783872287, 60, 6.0), 0.059524853427, 0.012731674411, 6.772663877266, 0.002468891194, 1.000364670619, 6.745788837085, 0.000705034578, 6.747576020414, 0.000908284921, 4844, 0.002468891194, 6.758474576271, -0.011720409801, 0.998268822416, 6.733029712319, -0.012054090187, 6.734595879159, -0.012071856333, 4773, -0.011720409801), ('detail', 10, 0.013927576602, 6.165911938936, (56, 6.192645077942, 61.926450779424, 0.012783872287, 60, 6.0), 0.059524853427, 0.012731674411, 6.772663877266, 0.002468891194, 1.000364670619, 6.745788837085, 0.000705034578, 6.747576020414, 0.000908284921, 4844, 0.002468891194, 6.758474576271, -0.011720409801, 0.998268822416, 6.733029712319, -0.012054090187, 6.734595879159, -0.012071856333, 4773, -0.011720409801), ('diffuse', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 29, 7.25), 0.028914625114, 0.006184502296, 6.771269177127, 0.001074191054, 1.000158664714, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4843, 0.001074191054, 6.754901960784, -0.015293025288, 0.997741124839, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4811, -0.015293025288), ('exc', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 30, 7.5), 0.028914625114, 0.006184502296, 6.769874476987, -0.000320509085, 0.99995265881, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4842, -0.000320509085, 6.756302521008, -0.013892465064, 0.997947996314, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4812, -0.013892465064), ('expected', 5, 0.006963788301, 7.165911938936, (28, 7.192645077942, 35.963225389712, 0.00742411804, 35, 7.0), 0.03458935694, 0.007398261487, 6.768479776848, -0.001715209224, 0.999746652906, 6.74428212096, -0.000801681546, 6.74602243003, -0.000645305462, 4841, -0.001715209224, 6.754558204769, -0.015636781304, 0.997690349933, 6.732050926176, -0.01303287633, 6.732764684151, -0.013903051342, 4804, -0.015636781304), ('failed', 5, 0.006963788301, 7.165911938936, (28, 7.192645077942, 35.963225389712, 0.00742411804, 37, 7.4), 0.03458935694, 0.007398261487, 6.769874476987, -0.000320509085, 0.99995265881, 6.74428212096, -0.000801681546, 6.74602243003, -0.000645305462, 4842, -0.000320509085, 6.755960729313, -0.01423425676, 0.99789751155, 6.732050926176, -0.01303287633, 6.732764684151, -0.013903051342, 4805, -0.01423425676), ('found', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.756643356643, -0.013551629429, 0.997998339862, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4819, -0.013551629429), ('g', 6, 0.008356545961, 6.902877533102, (34, 6.91253715875, 41.475222952498, 0.00856199486, 42, 7.0), 0.039983649859, 0.008552038056, 6.769874476987, -0.000320509085, 0.99995265881, 6.744687273059, -0.000396529447, 6.746473034256, -0.000194701237, 4842, -0.000320509085, 6.754213483146, -0.015981502926, 0.997639432401, 6.731647477201, -0.013436325305, 6.732561980006, -0.014105755486, 4797, -0.015981502926), ('get', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 30, 7.5), 0.028914625114, 0.006184502296, 6.769874476987, -0.000320509085, 0.99995265881, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4842, -0.000320509085, 6.759103641457, -0.011091344616, 0.998361739265, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4814, -0.011091344616), ('group', 13, 0.018105849582, 5.787400315682, (72, 5.830074998558, 75.79097498125, 0.015646014464, 73, 5.615384615385), 0.072631981547, 0.015535136798, 6.771269177127, 0.001074191054, 1.000158664714, 6.746341431773, 0.001257629266, 6.748077420193, 0.001409684701, 4843, 0.001074191054, 6.760283687943, -0.009911298129, 0.998536039486, 6.736382627783, -0.008701174723, 6.737959935248, -0.008707800244, 4754, -0.009911298129), ('help', 5, 0.006963788301, 7.165911938936, (28, 7.192645077942, 35.963225389712, 0.00742411804, 36, 7.2), 0.03458935694, 0.007398261487, 6.769874476987, -0.000320509085, 0.99995265881, 6.74428212096, -0.000801681546, 6.74602243003, -0.000645305462, 4842, -0.000320509085, 6.758765778401, -0.011429207671, 0.998311834785, 6.732050926176, -0.01303287633, 6.732764684151, -0.013903051342, 4807, -0.011429207671), ('hint', 5, 0.006963788301, 7.165911938936, (28, 7.192645077942, 35.963225389712, 0.00742411804, 38, 7.6), 0.03458935694, 0.007398261487, 6.768479776848, -0.001715209224, 0.999746652906, 6.74428212096, -0.000801681546, 6.74602243003, -0.000645305462, 4841, -0.001715209224, 6.760168302945, -0.010026683127, 0.998518996403, 6.732050926176, -0.01303287633, 6.732764684151, -0.013903051342, 4808, -0.010026683127), ('is_file', 10, 0.013927576602, 6.165911938936, (56, 6.192645077942, 61.926450779424, 0.012783872287, 63, 6.3), 0.059524853427, 0.012731674411, 6.768479776848, -0.001715209224, 0.999746652906, 6.745788837085, 0.000705034578, 6.747576020414, 0.000908284921, 4841, -0.001715209224, 6.755649717514, -0.014545268558, 0.997851573169, 6.733029712319, -0.012054090187, 6.734595879159, -0.012071856333, 4771, -0.014545268558), ('join', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.767085076709, -0.003109909364, 0.999540647002, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4840, -0.003109909364, 6.760839160839, -0.009355825233, 0.998618086296, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4822, -0.009355825233), ('len', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 31, 7.75), 0.028914625114, 0.006184502296, 6.768479776848, -0.001715209224, 0.999746652906, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4841, -0.001715209224, 6.756302521008, -0.013892465064, 0.997947996314, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4812, -0.013892465064), ('line', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.767085076709, -0.003109909364, 0.999540647002, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4840, -0.003109909364, 6.759440559441, -0.010754426632, 0.998411504151, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4821, -0.010754426632), ('lines', 6, 0.008356545961, 6.902877533102, (34, 6.91253715875, 41.475222952498, 0.00856199486, 40, 6.666666666667), 0.039983649859, 0.008552038056, 6.769874476987, -0.000320509085, 0.99995265881, 6.744687273059, -0.000396529447, 6.746473034256, -0.000194701237, 4842, -0.000320509085, 6.754213483146, -0.015981502926, 0.997639432401, 6.731647477201, -0.013436325305, 6.732561980006, -0.014105755486, 4797, -0.015981502926), ('link', 7, 0.009749303621, 6.680485111765, (39, 6.714597781138, 47.002184467964, 0.009702960784, 47, 6.714285714286), 0.045144729721, 0.009655933062, 6.767085076709, -0.003109909364, 0.999540647002, 6.745024197634, -5.9604872e-05, 6.74676233477, 9.4599277e-05, 4840, -0.003109909364, 6.758087201125, -0.012107784947, 0.998211604692, 6.731585511038, -0.013498291468, 6.73274049909, -0.013927236402, 4793, -0.012107784947), ('list', 12, 0.016713091922, 5.902877533102, (67, 5.933910809542, 71.206929714507, 0.014699700757, 72, 6.0), 0.068382667174, 0.014626257835, 6.768479776848, -0.001715209224, 0.999746652906, 6.746173559913, 0.001089757407, 6.747961119521, 0.001293384028, 4841, -0.001715209224, 6.759206798867, -0.010988187206, 0.998376976257, 6.735083262681, -0.010000539825, 6.736531448317, -0.010136287175, 4760, -0.010988187206), ('m', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.767085076709, -0.003109909364, 0.999540647002, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4840, -0.003109909364, 6.755244755245, -0.014950230828, 0.997791757718, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4818, -0.014950230828), ('matched', 6, 0.008356545961, 6.902877533102, (34, 6.91253715875, 41.475222952498, 0.00856199486, 41, 6.833333333333), 0.039983649859, 0.008552038056, 6.767085076709, -0.003109909364, 0.999540647002, 6.744687273059, -0.000396529447, 6.746473034256, -0.000194701237, 4840, -0.003109909364, 6.754213483146, -0.015981502926, 0.997639432401, 6.731647477201, -0.013436325305, 6.732561980006, -0.014105755486, 4797, -0.015981502926), ('minimum', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.759440559441, -0.010754426632, 0.998411504151, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4821, -0.010754426632), ('missing', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 30, 7.5), 0.028914625114, 0.006184502296, 6.768479776848, -0.001715209224, 0.999746652906, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4841, -0.001715209224, 6.757703081232, -0.01249190484, 0.99815486779, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4813, -0.01249190484), ('model', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.767085076709, -0.003109909364, 0.999540647002, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4840, -0.003109909364, 6.759440559441, -0.010754426632, 0.998411504151, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4821, -0.010754426632), ('name', 12, 0.016713091922, 5.902877533102, (67, 5.933910809542, 71.206929714507, 0.014699700757, 72, 6.0), 0.068382667174, 0.014626257835, 6.769874476987, -0.000320509085, 0.99995265881, 6.746173559913, 0.001089757407, 6.747961119521, 0.001293384028, 4842, -0.000320509085, 6.757790368272, -0.0124046178, 0.998167760629, 6.735083262681, -0.010000539825, 6.736531448317, -0.010136287175, 4759, -0.0124046178), ('ok', 5, 0.006963788301, 7.165911938936, (28, 7.192645077942, 35.963225389712, 0.00742411804, 37, 7.4), 0.03458935694, 0.007398261487, 6.768479776848, -0.001715209224, 0.999746652906, 6.74428212096, -0.000801681546, 6.74602243003, -0.000645305462, 4841, -0.001715209224, 6.758765778401, -0.011429207671, 0.998311834785, 6.732050926176, -0.01303287633, 6.732764684151, -0.013903051342, 4807, -0.011429207671), ('os', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.767085076709, -0.003109909364, 0.999540647002, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4840, -0.003109909364, 6.760839160839, -0.009355825233, 0.998618086296, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4822, -0.009355825233), ('p', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 29, 7.25), 0.028914625114, 0.006184502296, 6.769874476987, -0.000320509085, 0.99995265881, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4842, -0.000320509085, 6.756302521008, -0.013892465064, 0.997947996314, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4812, -0.013892465064), ('parser', 7, 0.009749303621, 6.680485111765, (39, 6.714597781138, 47.002184467964, 0.009702960784, 48, 6.857142857143), 0.045144729721, 0.009655933062, 6.772663877266, 0.002468891194, 1.000364670619, 6.745024197634, -5.9604872e-05, 6.74676233477, 9.4599277e-05, 4844, 0.002468891194, 6.755274261603, -0.014920724469, 0.997796115991, 6.731585511038, -0.013498291468, 6.73274049909, -0.013927236402, 4791, -0.014920724469), ('path', 10, 0.013927576602, 6.165911938936, (56, 6.192645077942, 61.926450779424, 0.012783872287, 62, 6.2), 0.059524853427, 0.012731674411, 6.774058577406, 0.003863591333, 1.000570676523, 6.745788837085, 0.000705034578, 6.747576020414, 0.000908284921, 4845, 0.003863591333, 6.754237288136, -0.015957697937, 0.997642948546, 6.733029712319, -0.012054090187, 6.734595879159, -0.012071856333, 4770, -0.015957697937), ('plugin', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 32, 8.0), 0.028914625114, 0.006184502296, 6.772663877266, 0.002468891194, 1.000364670619, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4844, 0.002468891194, 6.757703081232, -0.01249190484, 0.99815486779, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4813, -0.01249190484), ('print', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.769874476987, -0.000320509085, 0.99995265881, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4842, -0.000320509085, 6.760839160839, -0.009355825233, 0.998618086296, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4822, -0.009355825233), ('proc', 8, 0.011142061281, 6.487840033823, (45, 6.50814690367, 52.065175229363, 0.010748146266, 53, 6.625), 0.050106161865, 0.01071712574, 6.772663877266, 0.002468891194, 1.000364670619, 6.745312630125, 0.000228827618, 6.747099264104, 0.000431528612, 4844, 0.002468891194, 6.756338028169, -0.013856957903, 0.997953240943, 6.731817504412, -0.013266298094, 6.733061181808, -0.013606553684, 4785, -0.013856957903), ('r', 7, 0.009749303621, 6.680485111765, (39, 6.714597781138, 47.002184467964, 0.009702960784, 48, 6.857142857143), 0.045144729721, 0.009655933062, 6.769874476987, -0.000320509085, 0.99995265881, 6.745024197634, -5.9604872e-05, 6.74676233477, 9.4599277e-05, 4842, -0.000320509085, 6.753867791842, -0.01632719423, 0.99758837164, 6.731585511038, -0.013498291468, 6.73274049909, -0.013927236402, 4790, -0.01632719423), ('readme', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.769874476987, -0.000320509085, 0.99995265881, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4842, -0.000320509085, 6.758041958042, -0.01215302803, 0.998204922007, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4820, -0.01215302803), ('rel', 9, 0.012534818942, 6.317915032381, (50, 6.356143810225, 57.205294292027, 0.011809253835, 55, 6.111111111111), 0.054893043072, 0.011740984002, 6.771269177127, 0.001074191054, 1.000158664714, 6.745564805114, 0.000481002608, 6.747301863993, 0.0006341285, 4843, 0.001074191054, 6.755994358251, -0.014200627821, 0.997902478754, 6.732308038576, -0.01277576393, 6.733736291111, -0.012931444382, 4778, -0.014200627821), ('returncode', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 29, 7.25), 0.028914625114, 0.006184502296, 6.771269177127, 0.001074191054, 1.000158664714, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4843, 0.001074191054, 6.757703081232, -0.01249190484, 0.99815486779, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4813, -0.01249190484), ('rgb', 8, 0.011142061281, 6.487840033823, (45, 6.50814690367, 52.065175229363, 0.010748146266, 54, 6.75), 0.050106161865, 0.01071712574, 6.774058577406, 0.003863591333, 1.000570676523, 6.745312630125, 0.000228827618, 6.747099264104, 0.000431528612, 4845, 0.003863591333, 6.754929577465, -0.015265408608, 0.997745203995, 6.731817504412, -0.013266298094, 6.733061181808, -0.013606553684, 4784, -0.015265408608), ('root', 23, 0.032033426184, 4.964278077766, (127, 5.011315313228, 115.26025220424, 0.023793909151, 116, 5.04347826087), 0.110226229975, 0.023576109655, 6.774058577406, 0.003863591333, 1.000570676523, 6.74752450437, 0.002440701863, 6.749313695537, 0.002645960044, 4845, 0.003863591333, 6.78273381295, 0.012538826877, 1.001852062888, 6.757046075386, 0.01196227288, 6.758867943776, 0.012200208284, 4702, 0.012538826877), ('run', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 29, 7.25), 0.028914625114, 0.006184502296, 6.771269177127, 0.001074191054, 1.000158664714, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4843, 0.001074191054, 6.756302521008, -0.013892465064, 0.997947996314, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4812, -0.013892465064), ('s', 6, 0.008356545961, 6.902877533102, (34, 6.91253715875, 41.475222952498, 0.00856199486, 42, 7.0), 0.039983649859, 0.008552038056, 6.771269177127, 0.001074191054, 1.000158664714, 6.744687273059, -0.000396529447, 6.746473034256, -0.000194701237, 4843, 0.001074191054, 6.754213483146, -0.015981502926, 0.997639432401, 6.731647477201, -0.013436325305, 6.732561980006, -0.014105755486, 4797, -0.015981502926), ('shutil', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 23, 7.666666666667), 0.022887983066, 0.004895473597, 6.769874476987, -0.000320509085, 0.99995265881, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4842, -0.000320509085, 6.755244755245, -0.014950230828, 0.997791757718, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4818, -0.014950230828), ('spec', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 30, 7.5), 0.028914625114, 0.006184502296, 6.769874476987, -0.000320509085, 0.99995265881, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4842, -0.000320509085, 6.756302521008, -0.013892465064, 0.997947996314, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4812, -0.013892465064), ('st_size', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.756643356643, -0.013551629429, 0.997998339862, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4819, -0.013551629429), ('stat', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 23, 7.666666666667), 0.022887983066, 0.004895473597, 6.767085076709, -0.003109909364, 0.999540647002, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4840, -0.003109909364, 6.756643356643, -0.013551629429, 0.997998339862, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4819, -0.013551629429), ('status', 5, 0.006963788301, 7.165911938936, (28, 7.192645077942, 35.963225389712, 0.00742411804, 36, 7.2), 0.03458935694, 0.007398261487, 6.768479776848, -0.001715209224, 0.999746652906, 6.74428212096, -0.000801681546, 6.74602243003, -0.000645305462, 4841, -0.001715209224, 6.758765778401, -0.011429207671, 0.998311834785, 6.732050926176, -0.01303287633, 6.732764684151, -0.013903051342, 4807, -0.011429207671), ('str', 21, 0.029247910864, 5.095522611044, (116, 5.142019004872, 107.982399102321, 0.022291495507, 108, 5.142857142857), 0.103302074872, 0.022095113344, 6.771269177127, 0.001074191054, 1.000158664714, 6.747337160717, 0.002253358211, 6.749126317645, 0.002458582152, 4843, 0.001074191054, 6.779053084648, 0.008858098576, 1.001308396375, 6.751958449588, 0.006874647082, 6.753803047204, 0.007135311711, 4713, 0.008858098576), ('strict', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 30, 7.5), 0.028914625114, 0.006184502296, 6.767085076709, -0.003109909364, 0.999540647002, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4840, -0.003109909364, 6.754901960784, -0.015293025288, 0.997741124839, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4811, -0.015293025288), ('subprocess', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 32, 8.0), 0.028914625114, 0.006184502296, 6.768479776848, -0.001715209224, 0.999746652906, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4841, -0.001715209224, 6.754901960784, -0.015293025288, 0.997741124839, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4811, -0.015293025288), ('tail', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.769874476987, -0.000320509085, 0.99995265881, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4842, -0.000320509085, 6.758041958042, -0.01215302803, 0.998204922007, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4820, -0.01215302803), ('text', 5, 0.006963788301, 7.165911938936, (28, 7.192645077942, 35.963225389712, 0.00742411804, 35, 7.0), 0.03458935694, 0.007398261487, 6.769874476987, -0.000320509085, 0.99995265881, 6.74428212096, -0.000801681546, 6.74602243003, -0.000645305462, 4842, -0.000320509085, 6.758765778401, -0.011429207671, 0.998311834785, 6.732050926176, -0.01303287633, 6.732764684151, -0.013903051342, 4807, -0.011429207671), ('tool', 4, 0.005571030641, 7.487840033823, (23, 7.476438043943, 29.905752175772, 0.006173635202, 30, 7.5), 0.028914625114, 0.006184502296, 6.768479776848, -0.001715209224, 0.999746652906, 6.74377371374, -0.001310088766, 6.745557911331, -0.001109824161, 4841, -0.001715209224, 6.75350140056, -0.016693585512, 0.997534253364, 6.732862933377, -0.012220869129, 6.73524927989, -0.011418455602, 4810, -0.016693585512), ('tuple', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.767085076709, -0.003109909364, 0.999540647002, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4840, -0.003109909364, 6.756643356643, -0.013551629429, 0.997998339862, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4819, -0.013551629429), ('validator', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.758041958042, -0.01215302803, 0.998204922007, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4820, -0.01215302803), ('visual', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.769874476987, -0.000320509085, 0.99995265881, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4842, -0.000320509085, 6.758041958042, -0.01215302803, 0.998204922007, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4820, -0.01215302803), ('visuals', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.758041958042, -0.01215302803, 0.998204922007, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4820, -0.01215302803), ('w', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.758041958042, -0.01215302803, 0.998204922007, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4820, -0.01215302803), ('which', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 24, 8.0), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.756643356643, -0.013551629429, 0.997998339862, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4819, -0.013551629429), ('world', 8, 0.011142061281, 6.487840033823, (45, 6.50814690367, 52.065175229363, 0.010748146266, 54, 6.75), 0.050106161865, 0.01071712574, 6.767085076709, -0.003109909364, 0.999540647002, 6.745312630125, 0.000228827618, 6.747099264104, 0.000431528612, 4840, -0.003109909364, 6.754929577465, -0.015265408608, 0.997745203995, 6.731817504412, -0.013266298094, 6.733061181808, -0.013606553684, 4784, -0.015265408608), ('wrong', 3, 0.004178272981, 7.902877533102, (17, 7.91253715875, 23.737611476249, 0.004900306568, 23, 7.666666666667), 0.022887983066, 0.004895473597, 6.768479776848, -0.001715209224, 0.999746652906, 6.74308999687, -0.001993805636, 6.744836846677, -0.001830888815, 4841, -0.001715209224, 6.758041958042, -0.01215302803, 0.998204922007, 6.734185324556, -0.01089847795, 6.736322351146, -0.010345384346, 4820, -0.01215302803)], (83, (-0.010709118452, -0.013551629429, -0.019140133752, 0.080175384298), (-0.000757403105, -0.000320509085, -0.005899309643, 0.006652991612)), ((0, 71, 6, 3, 3, 0), ([], ['Optional', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'help', 'hint', 'is_file', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'p', 'parser', 'path', 'plugin', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], ['PASS', 'Path', 'group', 'join', 'os', 'print'], ['FAIL', 'append', 'str'], ['Check', 'checks', 'root'], []), [('checks', 43, 4.061575279121, 236, 0.080175384298, 0.006652991612), ('Check', 33, 4.443445914465, 181, 0.04002399203, 0.002468891194), ('root', 23, 4.964278077766, 127, 0.012538826877, 0.003863591333), ('append', 22, 5.028408415186, 121, 0.004230301284, -0.000320509085), ('str', 21, 5.095522611044, 116, 0.008858098576, 0.001074191054), ('FAIL', 19, 5.239912520379, 105, 0.005198433098, -0.004504609503), ('WARN', 14, 5.680485111765, 78, -0.0116722588, -0.003109909364), ('PASS', 13, 5.787400315682, 72, -0.007074418697, -0.003109909364), ('group', 13, 5.787400315682, 72, -0.009911298129, 0.001074191054), ('Path', 12, 5.902877533102, 67, -0.008155326016, -0.003109909364)], [('Optional', 3, 7.902877533102, 17, -0.013551629429, -0.005899309643), ('arg', 3, 7.902877533102, 17, -0.013551629429, -0.003109909364), ('argv', 3, 7.902877533102, 17, -0.014950230828, -0.004504609503), ('attrib', 3, 7.902877533102, 17, -0.016348832226, -0.001715209224), ('base', 3, 7.902877533102, 17, -0.016348832226, -0.001715209224), ('found', 3, 7.902877533102, 17, -0.013551629429, -0.001715209224), ('join', 3, 7.902877533102, 17, -0.009355825233, -0.003109909364), ('line', 3, 7.902877533102, 17, -0.010754426632, -0.003109909364), ('m', 3, 7.902877533102, 17, -0.014950230828, -0.003109909364), ('minimum', 3, 7.902877533102, 17, -0.010754426632, -0.001715209224)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-tans inventory")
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
