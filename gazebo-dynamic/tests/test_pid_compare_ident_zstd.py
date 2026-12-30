import ast,collections,math,os,unittest
# Distinct case-sensitively; ZSTD-model FSE-literal sequence profile.
# Prefix rule: sequence crossing k counted in first prefix >= its end position; header labelled separately.
# Header symbol definitions: 6 bits per LL/ML symbol excluding EOB, 8 per explicit OF symbol.
# Dis-merged variant pinned literally as f_i<2 merged, as stated.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 3830, 8.131634819533, 1.451095703504, 1.217212365395, 0.821549327324, 683.466076350301, 1004, 2826, 0.262140992167, 0.737859007833, 6.0, 2621, 20, 383, 19, 383, 88, 1, 0.052631578947, 18, 0.947368421053, 1.0, 1.0, 1.0, 4.095238095238, 2.263157894737, 4.0, 3768, -62, 3773, -57, 3808, -22, 3768, -62, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21, 6.743099787686, 393, 6.711252653928, 3149, 6.791932059448, 28, 6.700636942675, 8.636942675159, 9.097664543524, 9.743099787686, 8.755838641189, 7.48195329087, 7.333333333333, 7.48195329087, 7.91932059448, 12.573248407643), [(-2092, 0.64674096589, 2092), (100, 1.026809651475, -100), (306, 1.086833144154, -306), (376, 1.108859293573, -376), (306, 1.086833144154, -306), (-294, 0.928709990301, 294), (-238, 0.941494591937, 238), (-455, 0.893815635939, 455), (-759, 0.834604488995, 759), (674, 1.213561470215, -674), (631, 1.197249140356, -631), (674.0, 1.213561470215, -674.0), (514, 1.155006031363, -514), (62, 1.016454352442, -62), (62, 1.016454352442, -62), (683.466076350301, 1.217212365395, -683.466076350301), (681.466076350301, 1.216439172286, -681.466076350301), (669, 1.211641885479, -669), (654, 1.205919395466, -654), (-275.6363548885, 0.932863914126, 275.6363548885), (366, 1.105658198614, -366), (637.481788252584, 1.199679922234, -637.481788252584), (584.074603928555, 1.179940858972, -584.074603928555), (874.866962991302, 1.296049941588, -874.866962991302), (-419, 0.901388562015, 419)], ([(0, 2, 0.1), (1, 2, 0.1), (2, 1, 0.05), (5, 1, 0.05), (6, 1, 0.05), (8, 2, 0.1), (10, 1, 0.05), (12, 2, 0.1), (19, 1, 0.05), (23, 1, 0.05), (24, 1, 0.05), (26, 1, 0.05), (42, 1, 0.05), (48, 1, 0.05), (63, 1, 0.05), (73, 1, 0.05)], [(3, 8, 0.421052631579), (4, 3, 0.157894736842), (5, 3, 0.157894736842), (6, 3, 0.157894736842), (8, 1, 0.052631578947), (11, 1, 0.052631578947)], [(3, 1, 0.052631578947), (4, 2, 0.105263157895), (6, 1, 0.052631578947), (7, 2, 0.105263157895), (10, 2, 0.105263157895), (11, 2, 0.105263157895), (12, 1, 0.052631578947), (20, 1, 0.052631578947), (25, 1, 0.052631578947), (29, 1, 0.052631578947), (33, 1, 0.052631578947), (34, 1, 0.052631578947), (47, 1, 0.052631578947), (58, 1, 0.052631578947), (95, 1, 0.052631578947)], (19.15, 11.0, 20.924327946197, 0, 73), (4.631578947368, 4.0, 2.057349503757, 3, 11), (22.421052631579, 11.0, 22.848046765473, 3, 95), [(4, 15, 0.882352941176), (5, 2, 0.117647058824)], [(1, 1, 0.166666666667), (3, 3, 0.5), (4, 2, 0.333333333333)], [(4, 16, 1.0)], [(0, 2, 4), (1, 2, 4), (2, 1, 5), (5, 1, 5), (6, 1, 4), (8, 2, 4), (10, 1, 4), (12, 2, 4), (19, 1, 4), (23, 1, 4), (24, 1, 4), (26, 1, 4), (42, 1, 4), (48, 1, 4), (63, 1, 4), (73, 1, 4)], [(3, 8, 1), (4, 3, 3), (5, 3, 3), (6, 3, 3), (8, 1, 4), (11, 1, 4)], [(('R', 1), 1, 4), (('OF', 3), 1, 4), (('OF', 4), 2, 4), (('OF', 6), 1, 4), (('OF', 7), 1, 4), (('OF', 10), 2, 4), (('OF', 11), 2, 4), (('OF', 12), 1, 4), (('OF', 20), 1, 4), (('OF', 25), 1, 4), (('OF', 29), 1, 4), (('OF', 33), 1, 4), (('OF', 34), 1, 4), (('OF', 47), 1, 4), (('OF', 58), 1, 4), (('OF', 95), 1, 4)], [('ArgumentParser', 1, 12, 0.000318721443), ('DAMPING', 2, 22, 0.000149161635), ('DT', 6, 63, 0.00028493697), ('DictReader', 1, 12, 0.000318721443), ('FRICTION', 2, 22, 0.000149161635), ('FeedforwardParams', 1, 12, 0.000318721443), ('INTEGRAL_CLAMP', 3, 32, 2.0398172e-05), ('KD', 3, 32, 2.0398172e-05), ('KI_PID', 3, 32, 2.0398172e-05), ('KP', 3, 32, 2.0398172e-05), ('Q_START', 4, 42, 0.00018995798), ('Q_STEP', 5, 53, 0.000115377162), ('TORQUE_CAP_NM', 2, 22, 0.000149161635), ('T_END', 3, 32, 2.0398172e-05), ('TorqueController', 1, 12, 0.000318721443), ('_', 10, 104, 0.000719035574), ('__file__', 1, 11, 7.4580818e-05), ('__name__', 1, 11, 7.4580818e-05), ('abs', 3, 32, 2.0398172e-05), ('action', 1, 11, 7.4580818e-05), ('add_argument', 2, 22, 0.000149161635), ('alpha', 1, 11, 7.4580818e-05), ('ap', 4, 42, 0.00018995798), ('append', 1, 11, 7.4580818e-05), ('argparse', 1, 11, 7.4580818e-05), ('args', 3, 32, 2.0398172e-05), ('ax', 3, 32, 2.0398172e-05), ('axes', 7, 73, 0.000454496777), ('axhline', 1, 11, 7.4580818e-05), ('band', 2, 22, 0.000149161635), ('bench', 4, 42, 0.00018995798), ('c', 3, 32, 2.0398172e-05), ('cap', 1, 11, 7.4580818e-05), ('col', 7, 73, 0.000454496777), ('cos', 1, 11, 7.4580818e-05), ('csv', 2, 22, 0.000149161635), ('ctl', 5, 53, 0.000115377162), ('default', 3, 32, 2.0398172e-05), ('dirname', 1, 11, 7.4580818e-05), ('dpi', 1, 11, 7.4580818e-05), ('dump', 1, 11, 7.4580818e-05), ('dumps', 1, 11, 7.4580818e-05), ('e', 5, 53, 0.000115377162), ('effector_mass', 1, 11, 7.4580818e-05), ('enumerate', 1, 11, 7.4580818e-05), ('err', 3, 32, 2.0398172e-05), ('exist_ok', 1, 11, 7.4580818e-05), ('f', 6, 63, 0.00028493697), ('ff', 2, 22, 0.000149161635), ('fig', 4, 42, 0.00018995798), ('figsize', 1, 11, 7.4580818e-05), ('float', 3, 32, 2.0398172e-05), ('gazebo', 3, 32, 2.0398172e-05), ('grav', 2, 22, 0.000149161635), ('grav_actual', 2, 22, 0.000149161635), ('grav_ff', 2, 22, 0.000149161635), ('gravity', 1, 11, 7.4580818e-05), ('grid', 1, 11, 7.4580818e-05), ('help', 1, 11, 7.4580818e-05), ('i', 2, 22, 0.000149161635), ('indent', 2, 22, 0.000149161635), ('inertia', 4, 42, 0.00018995798), ('insert', 1, 11, 7.4580818e-05), ('int', 2, 22, 0.000149161635), ('integral', 2, 22, 0.000149161635), ('item', 2, 22, 0.000149161635), ('items', 1, 11, 7.4580818e-05), ('join', 1, 11, 7.4580818e-05), ('json', 2, 22, 0.000149161635), ('k', 3, 32, 2.0398172e-05), ('key', 3, 32, 2.0398172e-05), ('ki', 8, 84, 0.00037991596), ('l_upper', 1, 11, 7.4580818e-05), ('label', 3, 32, 2.0398172e-05), ('legend', 1, 11, 7.4580818e-05), ('len', 6, 63, 0.00028493697), ('list', 1, 11, 7.4580818e-05), ('log', 1, 11, 7.4580818e-05), ('ls', 1, 11, 7.4580818e-05), ('lw', 1, 11, 7.4580818e-05), ('m', 1, 11, 7.4580818e-05), ('main', 2, 22, 0.000149161635), ('makedirs', 1, 11, 7.4580818e-05), ('math', 3, 32, 2.0398172e-05), ('matplotlib', 1, 11, 7.4580818e-05), ('max', 8, 84, 0.00037991596), ('min', 1, 11, 7.4580818e-05), ('name', 5, 53, 0.000115377162), ('newline', 1, 11, 7.4580818e-05), ('open', 2, 22, 0.000149161635), ('os', 2, 22, 0.000149161635), ('out', 3, 32, 2.0398172e-05), ('out_dir', 1, 11, 7.4580818e-05), ('p', 8, 84, 0.00037991596), ('parse_args', 1, 11, 7.4580818e-05), ('parse_gazebo_log', 2, 22, 0.000149161635), ('path', 7, 73, 0.000454496777), ('payload', 6, 63, 0.00028493697), ('payload_kg', 5, 53, 0.000115377162), ('payload_mass', 2, 22, 0.000149161635), ('plant_coeffs', 3, 32, 2.0398172e-05), ('plot', 1, 11, 7.4580818e-05), ('plt', 1, 11, 7.4580818e-05), ('print', 1, 11, 7.4580818e-05), ('q', 5, 53, 0.000115377162), ('qd', 6, 63, 0.00028493697), ('qdd', 2, 22, 0.000149161635), ('qdes', 3, 32, 2.0398172e-05), ('qq', 3, 32, 2.0398172e-05), ('r', 7, 73, 0.000454496777), ('range', 2, 22, 0.000149161635), ('rod_mass', 1, 11, 7.4580818e-05), ('rows', 12, 125, 0.000814014564), ('run_step', 3, 32, 2.0398172e-05), ('saturation_fraction', 1, 11, 7.4580818e-05), ('savefig', 1, 11, 7.4580818e-05), ('sel', 2, 22, 0.000149161635), ('series', 3, 32, 2.0398172e-05), ('set_title', 1, 11, 7.4580818e-05), ('set_xlabel', 1, 11, 7.4580818e-05), ('settling', 2, 22, 0.000149161635), ('sharex', 1, 11, 7.4580818e-05), ('split', 1, 11, 7.4580818e-05), ('sqrt', 1, 11, 7.4580818e-05), ('ss', 3, 32, 2.0398172e-05), ('stats', 3, 32, 2.0398172e-05), ('step', 1, 11, 7.4580818e-05), ('subplots', 1, 11, 7.4580818e-05), ('sum', 4, 42, 0.00018995798), ('suptitle', 1, 11, 7.4580818e-05), ('sweep', 2, 22, 0.000149161635), ('sys', 1, 11, 7.4580818e-05), ('t', 8, 84, 0.00037991596), ('tanh', 1, 11, 7.4580818e-05), ('tau', 6, 63, 0.00028493697), ('taus', 4, 42, 0.00018995798), ('tight_layout', 1, 11, 7.4580818e-05), ('tip', 2, 22, 0.000149161635), ('track', 4, 42, 0.00018995798), ('upper_arm_com', 1, 11, 7.4580818e-05), ('upper_arm_inertia', 1, 11, 7.4580818e-05), ('upper_arm_mass', 1, 11, 7.4580818e-05), ('use', 1, 11, 7.4580818e-05), ('w', 2, 22, 0.000149161635), ('writer', 1, 11, 7.4580818e-05), ('writerow', 1, 11, 7.4580818e-05), ('x', 9, 94, 0.000549475767)], [('rows', 12), ('_', 10), ('x', 9), ('ki', 8), ('max', 8), ('p', 8), ('t', 8), ('axes', 7), ('col', 7), ('path', 7)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], (95, 4, 11), True), [(1, 1, 42, 8, 10, 301, 4, 4, 4, 313), (2, 51, 73, 3, 33, 497, 4, 1, 4, 819), (3, 127, 23, 5, 11, 148, 4, 3, 4, 978), (4, 155, 26, 3, 29, 163, 4, 1, 4, 1150), (5, 184, 10, 3, 20, 56, 4, 1, 4, 1215), (6, 197, 1, 6, 10, 6, 4, 3, 4, 1232), (7, 204, 48, 3, 58, 306, 4, 1, 4, 1547), (8, 255, 8, 4, 34, 50, 4, 3, 4, 1608), (9, 267, 0, 3, 25, 0, 4, 1, 4, 1617), (10, 270, 0, 6, 7, 0, 4, 3, 4, 1628)], [(11, 276, 1, 4, 7, 6, 4, 3, 4, 1645), (12, 281, 5, 5, 4, 31, 5, 3, 4, 1688), (13, 291, 63, 3, 47, 450, 4, 1, 4, 2147), (14, 357, 6, 6, 12, 43, 4, 3, 4, 2201), (15, 369, 12, 4, 6, 90, 4, 3, 4, 2302), (16, 385, 24, 3, 3, 166, 4, 1, 4, 2477), (17, 412, 2, 11, 11, 13, 5, 4, 4, 2503), (18, 425, 12, 3, 4, 84, 4, 1, 4, 2596), (19, 440, 19, 5, 95, 135, 4, 3, 4, 2742), (20, 464, 8, 0, 0, 64, 4, 0, 0, 2810)], (), (), [(1, 0, 0, 0.0, 1004.0, 0.0, 0.0), (2, 0, 0, 0.0, 502.0, 0.0, 0.0), (4, 0, 0, 0.0, 251.0, 0.0, 0.0), (8, 0, 0, 0.0, 125.5, 0.0, 0.0), (16, 0, 0, 0.0, 62.75, 0.0, 0.0), (32, 0, 0, 0.0, 31.375, 0.0, 0.0), (64, 1, 313, 4.890625, 20.578125, 4.890625, 0.0), (128, 2, 819, 6.3984375, 14.2421875, 1.5078125, 1.308306709265), (256, 7, 1547, 6.04296875, 9.96484375, -0.35546875, 0.944444444444), (471, 20, 2810, 5.966029723992, 8.097664543524, -0.076939026008, 0.987268008624)], [(8.061571125265, 914, 2883, 15, 401, 14, -0.070063694268, 0.99138381201, 1), (8.148619957537, 992, 2846, 19, 388, 18, 0.016985138004, 1.002088772846, 1), (8.131634819533, 1004, 2826, 20, 383, 19, 0.0, 1.0, 1), (8.123142250531, 994, 2832, 21, 383, 20, -0.008492569002, 0.998955613577, 1), (8.131634819533, 1004, 2826, 20, 383, 19, 0.0, 1.0, 1), (8.131634819533, 1004, 2826, 20, 383, 19, 0.0, 1.0, 1), (8.377919320594, 1184, 2762, 49, 326, 48, 0.246284501062, 1.030287206266, 1), (7.974522292994, 874, 2882, 12, 407, 11, -0.157112526539, 0.980678851175, 1), (8.146496815287, 1004, 2833, 20, 384, 19, 0.014861995754, 1.00182767624, 1), (8.131634819533, 1004, 2826, 20, 383, 19, 0.0, 1.0, 1), (8.148619957537, 1012, 2826, 20, 383, 19, 0.016985138004, 1.002088772846, 1), (8.11889596603, 1000, 2824, 20, 383, 19, -0.012738853503, 0.998433420366, 1), (8.131634819533, 1004, 2826, 20, 383, 19, 0.0, 1.0, 1), (8.131634819533, 1004, 2826, 20, 383, 19, 0.0, 1.0, 1), (8.127388535032, 1004, 2824, 20, 383, 19, -0.004246284501, 0.999477806789, 1), (8.125265392781, 1004, 2823, 20, 383, 19, -0.006369426752, 0.999216710183, 1), (8.133757961783, 1004, 2827, 20, 383, 19, 0.002123142251, 1.000261096606, 1), (7.736730360934, 818, 2826, 20, 383, 19, -0.394904458599, 0.951436031332, 1), (8.526539278132, 1190, 2826, 20, 383, 19, 0.394904458599, 1.048563968668, 1), (6.0, 0, 2826, 20, 383, 19, -2.131634819533, 0.737859007833, 1), (8.131634819533, 1004, 2826, 20, 383, 19, 0.0, 1.0, 1), (8.131634819533, 1004, 2826, 20, 383, 19, 0.0, 1.0, 1), (8.163481953291, 1024, 2821, 21, 380, 20, 0.031847133758, 1.003916449086, 1), (7.193205944798, 904, 2484, 28, 356, 27, -0.938428874735, 0.884595300261, 1), (7.348448687351, 814, 2265, 23, 319, 22, -0.783186132182, 0.903686509593, 1), (7.193205944798, 904, 2484, 28, 356, 27, -0.938428874735, 0.884595300261, 1), (7.210191082803, 1138, 2258, 29, 312, 28, -0.92144373673, 0.886684073107, 1), (7.537154989384, 1036, 2514, 25, 350, 24, -0.594479830149, 0.926892950392, 1), (8.002123142251, 1046, 2723, 25, 364, 24, -0.129511677282, 0.98407310705, 1), (7.770212765957, 518, 1308, 7, 207, 6, -0.361422053575, 0.955553580357, 1), (8.148305084746, 660, 1263, 12, 183, 11, 0.016670265213, 1.002050050892, 1), (8.690677966102, 566, 1485, 5, 223, 4, 0.559043146569, 1.068749170244, 1), (8.310638297872, 526, 1427, 5, 221, 4, 0.179003478339, 1.022013221488, 1)], 0.589523980963135, [], [(8.114893617021, -0.016741202512, 0.997941225487), (8.087954110899, -0.043680708634, 0.994628299278)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (8.715111684238, 5.489254742014, 5.186094828648, 5.083079324106, 5.186094828648, 6.069084867578, 5.986672463944, 6.306020528024, 6.753402147749, 4.644527604771, 4.707808557561, 19.408121055678, 4.651885855096, 2182.720471583268, 4.673960606069, 272.406841960059, 6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(5.892709291614, 1.882070921114, 4.44161358811, 1.546214099217, 94.120005565457), (1.238781478451, 1.185431363687, -0.212314225053, 0.973890339426, 19.786165221504), (0.801414174841, 1.11996250017, -0.649681528662, 0.920104438642, 12.800411977501), (0.652794217304, 1.097715798975, -0.7983014862, 0.90182767624, 10.42661233148), (0.801414174841, 1.11996250017, -0.649681528662, 0.920104438642, 12.800411977501), (2.07529952516, 1.310648510414, 0.624203821656, 1.076762402089, 33.147266086247), (1.95640355913, 1.292851149458, 0.505307855626, 1.062140992167, 31.248226369431), (2.417125427495, 1.361815923163, 0.966029723992, 1.118798955614, 38.607005272094), (3.062560671657, 1.458430168354, 1.611464968153, 1.19817232376, 48.916078020526), (0.020097826646, 1.003008413887, -1.430997876858, 0.824020887728, 0.321008124136), (0.111392943419, 1.016674244621, -1.339702760085, 0.835248041775, 1.779199335263), (21.319460883971, 4.191278505176, 19.868365180467, 3.443342036554, 340.520408822375), (0.030713537899, 1.004597463972, -1.420382165605, 0.825326370757, 0.490565241709), (3142.319460883971, 471.369143314255, 3140.868365180467, 387.253002610966, 50190.00777243923), (0.062560671657, 1.009364614228, -1.388535031847, 0.829242819843, 0.999236594428), (386.319460883971, 58.827587590506, 384.868365180467, 48.329765013055, 6170.402782330915), (2.03631089435, 1.304812360048, 0.585215190846, 1.071967716681, 32.5245287396), (14.319460883971, 3.143458878882, 12.868365180467, 2.582506527415, 228.714445494814), (0.67402563981, 1.100893899145, -0.777070063694, 0.904438642298, 10.765726566626), (-5.761218521549, 0.137611737393, -7.212314225053, 0.113054830287, -92.019798106057), (0.097631184921, 1.014614267385, -1.353464518583, 0.833555668864, 1.559392668698), (0.211022234441, 1.031587605547, -1.240073469063, 0.847500103413, 3.370506315031), (-4.72300196104, 0.293020835743, -6.174097664544, 0.240731070496, -75.437112007429), (-0.406371309217, 0.939170880949, -1.85746701272, 0.771575205485, -6.490676527949), (-5.850030641453, 0.124317582781, -7.301126344957, 0.102133026508, -93.438330194769), (2.340692306476, 1.350374762549, 0.889596602972, 1.109399477807, 37.386194025569), (-1.401805974009, 0.790165741168, -2.852901677513, 0.649160133131, -22.390038188911), (0.020097826646, 1.003008413887, -1.430997876858, 0.824020887728, 0.321008124136), (-6.660441289383, 0.003008413887, -8.111536992887, 0.002471560405, -106.382436363733), (0.359800586731, 1.053858016618, -1.091295116773, 0.865796344648, 5.746835886469), (1.319460883971, 1.197508144336, -0.131634819533, 0.983812010444, 21.074799315058), (0.0, 1.0, -1.451095703504, 0.821549327324, 0.0), (0.004246284501, 1.000635620034, -1.446849419003, 0.822071520535, 0.067822847029), (0.511115333778, 1.076508096862, -0.939980369726, 0.884404502835, 8.163677466366), (-0.68696923549, 0.897168593199, -2.138064938994, 0.737068254239, -10.972465307198), (0.293366919456, 1.043913659416, -1.157728784047, 0.857626564677, 4.685738719751), (-0.194147930854, 0.97093828395, -1.645243634357, 0.797673694052, -3.100985205304), (0.184701840492, 1.027647744783, -1.266393863012, 0.844263313452, 2.950109600651), (0.094970887194, 1.014216051361, -1.35612481631, 0.833228514757, 1.516901647258), (0.0, 1.0, -1.451095703504, 0.821549327324, 0.0), (0.167156380737, 1.025021390914, -1.283939322767, 0.842105634198, 2.669868596382), (-0.528159700629, 0.920940557123, -1.979255404133, 0.75659809521, -8.435914874227), (0.369726898004, 1.055343871442, -1.0813688055, 0.867017047679, 5.905381714205), (-0.201175666464, 0.969886312621, -1.652271369967, 0.796809447714, -3.213234169575), (0.047923549253, 1.007173605067, -1.403172154251, 0.827442797741, 0.765448370049), (-0.054750609422, 0.991804462414, -1.505846312926, 0.814816288933, -0.874492089886), (-0.187221477956, 0.971975094419, -1.63831718146, 0.798525484995, -2.990353956927), (0.234595678216, 1.035116279411, -1.216500025288, 0.850399083052, 3.747027970772), (0.223602416104, 1.033470714297, -1.2274932874, 0.84904717014, 3.57144050498), (0.202547144894, 1.030318981953, -1.24854855861, 0.846457866552, 3.235139807732), (0.309166334236, 1.0462786504, -1.141929369268, 0.85956952143, 4.938091403963), (0.258236513792, 1.038655041054, -1.192859189711, 0.853306350299, 4.124626027272), (0.325021341142, 1.048651962888, -1.126074362362, 0.861519314707, 5.191332021197), (-6.61793064872, 0.009371768688, -8.069026352223, 0.007699370262, -105.703444487869), (0.32299278514, 1.048348311346, -1.128102918364, 0.861269849987, 5.158931355778), (-6.660801648883, 0.002954472207, -8.111897352387, 0.002427244654, -106.388192126743), (-5.257581542286, 0.21300041045, -6.70867724579, 0.174990343925, -83.975567015498), (-0.488853417947, 0.926824256328, -1.93994912145, 0.761431844333, -7.808103902784), (-6.625404273702, 0.00825305284, -8.076499977206, 0.006780290009, -105.822815322258)], [(86.674731810364, 1.844986645807, -91.206812927829, 0.674791951118), (84.606549992182, 1.824824068076, -93.274994746011, 0.667417618519), (105.071742243639, 2.024337972477, -72.809802494554, 0.74038854063), (161.065836104842, 2.570220960155, -16.815708633351, 0.94004171816), (116.089876458517, 2.131753087342, -61.791668279676, 0.779674925224), (74.424731810364, 1.725562146938, -103.456812927829, 0.631113211878), (74.424731810364, 1.725562146938, -103.456812927829, 0.631113211878), (96.314328413336, 1.938962482021, -81.567216324857, 0.709163006335), (116.297198720966, 2.133774259366, -61.584346017227, 0.78041415584), (69.24632439307, 1.675078170549, -108.635220345123, 0.61264902353), (62.66816856454, 1.610948132728, -115.213376173653, 0.589193876337), (-78.854168893791, 0.231255542535, -256.735713631984, 0.084580221276), (-95.80186572915, 0.066033485264, -273.683410467343, 0.024151320803), (-102.263166278808, 0.003042662392, -280.144711017001, 0.001112834121)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.126278845245, 0.126278845245, 6.843342036554, 281.942307692308, 6.843342036554), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.142089770131, 0.268368615376, 6.256390191075, 176.4375, 6.256390191075), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.156282424746, 0.424651040122, 6.382664825116, 173.521739130435, 6.382664825116), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.10508948723, 0.529740527351, 6.169628646122, 214.75, 6.169628646122), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.043779328586, 0.573519855937, 6.168507397737, 25.5, 6.168507397737), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.104311154357, 0.677831010294, 6.12393402036, 174.5, 6.12393402036), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.037634293035, 0.715465303329, 5.050163703427, 180.0, 5.050163703427), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.07101262492, 0.786477928248, 6.253549281984, 105.75, 6.253549281984), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.075604644697, 0.862082572946, 5.918163576584, 217.5, 5.918163576584), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.862082572946, 0.0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.137917427054, 1.0, 4.798164314062, 120.0, 4.798164314062)], [('DT', 6, 0.012738853503, 6.294620748892, (6, 0, 41.060052219321, 0.010720640266), 0.055580874201, 0.012002961166, 8.131914893617, 0.000280074084, 1.000034442531, 6.68109215425, 0.000553038221, 0.000280074084, 8.124731182796, -0.006903636737, 0.999151014908, 6.667022364246, -0.013516751783, -0.006903636737), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.117521367521, -0.014113452012, 0.99826437705, 6.667384165276, -0.013154950753, -0.014113452012), ('KD', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.117521367521, -0.014113452012, 0.99826437705, 6.667384165276, -0.013154950753, -0.014113452012), ('KI_PID', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.117521367521, -0.014113452012, 0.99826437705, 6.667384165276, -0.013154950753, -0.014113452012), ('KP', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.117521367521, -0.014113452012, 0.99826437705, 6.667384165276, -0.013154950753, -0.014113452012), ('Q_START', 4, 0.008492569002, 6.879583249613, (4, 0, 27.373368146214, 0.007147093511), 0.040497356543, 0.00874560188, 8.129787234043, -0.00184758549, 0.999772790401, 6.679698490352, -0.000840625677, -0.00184758549, 8.145610278373, 0.01397545884, 1.001718653032, 6.66652973132, -0.014009384709, 0.01397545884), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (5, 0, 34.216710182768, 0.008933866888), 0.04825286817, 0.010420442483, 8.134042553191, 0.002407733659, 1.000296094661, 6.680474081792, -6.5034237e-05, 0.002407733659, 8.148068669528, 0.016433849995, 1.002020977375, 6.666460508509, -0.01407860752, 0.016433849995), ('T_END', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.119658119658, -0.011976699875, 0.998527147352, 6.667384165276, -0.013154950753, -0.011976699875), ('_', 15, 0.031847133758, 4.972692654004, (13, 5, 79.133420365535, 0.020661467458), 0.109770952004, 0.023705573059, 8.134042553191, 0.002407733659, 1.000296094661, 6.684071421262, 0.003532305233, 0.002407733659, 8.19298245614, 0.061347636607, 1.007544317713, 6.690025040516, 0.009485924487, 0.061347636607), ('abs', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.157446808511, 0.025811988978, 1.003174268096, 6.678655458446, -0.001883657583, 0.025811988978, 8.111111111111, -0.020523708422, 0.997476066144, 6.667384165276, -0.013154950753, -0.020523708422), ('ap', 4, 0.008492569002, 6.879583249613, (4, 0, 27.373368146214, 0.007147093511), 0.040497356543, 0.00874560188, 8.134042553191, 0.002407733659, 1.000296094661, 6.679698490352, -0.000840625677, 0.002407733659, 8.119914346895, -0.011720472638, 0.998558657281, 6.66652973132, -0.014009384709, -0.011720472638), ('args', 6, 0.012738853503, 6.294620748892, (6, 3, 27.563359442994, 0.007196699593), 0.055580874201, 0.012002961166, 8.129787234043, -0.00184758549, 0.999772790401, 6.68109215425, 0.000553038221, -0.00184758549, 8.111827956989, -0.019806862544, 0.997564221343, 6.667022364246, -0.013516751783, -0.019806862544), ('ax', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.157446808511, 0.025811988978, 1.003174268096, 6.678655458446, -0.001883657583, 0.025811988978, 8.143162393162, 0.011527573629, 1.001417620673, 6.667384165276, -0.013154950753, 0.011527573629), ('axes', 9, 0.019108280255, 5.70965824817, (9, 2, 52.085212437693, 0.013599272177), 0.075623570382, 0.016331279268, 8.106382978723, -0.02525184081, 0.996894616966, 6.682430857406, 0.001891741376, -0.02525184081, 8.177489177489, 0.045854357956, 1.005639008511, 6.671618171492, -0.008920944537, 0.045854357956), ('bench', 4, 0.008492569002, 6.879583249613, (4, 0, 27.373368146214, 0.007147093511), 0.040497356543, 0.00874560188, 8.129787234043, -0.00184758549, 0.999772790401, 6.679698490352, -0.000840625677, -0.00184758549, 8.145610278373, 0.01397545884, 1.001718653032, 6.66652973132, -0.014009384709, 0.01397545884), ('c', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.104255319149, -0.027379500384, 0.996632964835, 6.678655458446, -0.001883657583, -0.027379500384, 8.141025641026, 0.009390821493, 1.001154850372, 6.667384165276, -0.013154950753, 0.009390821493), ('col', 9, 0.019108280255, 5.70965824817, (9, 2, 52.085212437693, 0.013599272177), 0.075623570382, 0.016331279268, 8.108510638298, -0.023124181235, 0.997156269096, 6.682430857406, 0.001891741376, -0.023124181235, 8.177489177489, 0.045854357956, 1.005639008511, 6.671618171492, -0.008920944537, 0.045854357956), ('ctl', 5, 0.010615711253, 6.557655154725, (5, 0, 34.216710182768, 0.008933866888), 0.04825286817, 0.010420442483, 8.131914893617, 0.000280074084, 1.000034442531, 6.680474081792, -6.5034237e-05, 0.000280074084, 8.12660944206, -0.005025377473, 0.999381996661, 6.666460508509, -0.01407860752, -0.005025377473), ('default', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.157446808511, 0.025811988978, 1.003174268096, 6.678655458446, -0.001883657583, 0.025811988978, 8.138888888889, 0.007254069356, 1.00089208007, 6.667384165276, -0.013154950753, 0.007254069356), ('e', 7, 0.014861995754, 6.072228327555, (7, 2, 39.416710182768, 0.010291569238), 0.062553366486, 0.013508704919, 8.142553191489, 0.010918371956, 1.001342703183, 6.681606143442, 0.001067027413, 0.010918371956, 8.163793103448, 0.032158283915, 1.003954713244, 6.668113963956, -0.012425152073, 0.032158283915), ('err', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.125531914894, -0.006102904639, 0.99924948614, 6.678655458446, -0.001883657583, -0.006102904639, 8.119658119658, -0.011976699875, 0.998527147352, 6.667384165276, -0.013154950753, -0.011976699875), ('f', 6, 0.012738853503, 6.294620748892, (6, 0, 41.060052219321, 0.010720640266), 0.055580874201, 0.012002961166, 8.129787234043, -0.00184758549, 0.999772790401, 6.68109215425, 0.000553038221, -0.00184758549, 8.120430107527, -0.011204712006, 0.998622083719, 6.667022364246, -0.013516751783, -0.011204712006), ('fig', 4, 0.008492569002, 6.879583249613, (4, 0, 27.373368146214, 0.007147093511), 0.040497356543, 0.00874560188, 8.104255319149, -0.027379500384, 0.996632964835, 6.679698490352, -0.000840625677, -0.027379500384, 8.094218415418, -0.037416404115, 0.99539866153, 6.66652973132, -0.014009384709, -0.037416404115), ('float', 7, 0.014861995754, 6.072228327555, (7, 4, 30.263359442994, 0.007901660429), 0.062553366486, 0.013508704919, 8.170212765957, 0.038577946425, 1.004744180879, 6.681606143442, 0.001067027413, 0.038577946425, 8.150862068966, 0.019227249433, 1.002364499865, 6.668113963956, -0.012425152073, 0.019227249433), ('gazebo', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.125531914894, -0.006102904639, 0.99924948614, 6.678655458446, -0.001883657583, -0.006102904639, 8.119658119658, -0.011976699875, 0.998527147352, 6.667384165276, -0.013154950753, -0.011976699875), ('inertia', 4, 0.008492569002, 6.879583249613, (4, 0, 27.373368146214, 0.007147093511), 0.040497356543, 0.00874560188, 8.129787234043, -0.00184758549, 0.999772790401, 6.679698490352, -0.000840625677, -0.00184758549, 8.10278372591, -0.028851093623, 0.996451993447, 6.66652973132, -0.014009384709, -0.028851093623), ('join', 3, 0.006369426752, 7.294620748892, (3, 2, 10.876675369887, 0.002839863021), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.132478632479, 0.000843812946, 1.000103769164, 6.667384165276, -0.013154950753, 0.000843812946), ('k', 4, 0.008492569002, 6.879583249613, (4, 1, 23.280026109661, 0.006078335799), 0.040497356543, 0.00874560188, 8.127659574468, -0.003975245065, 0.99951113827, 6.679698490352, -0.000840625677, -0.003975245065, 8.156316916488, 0.024682096955, 1.003035317928, 6.66652973132, -0.014009384709, 0.024682096955), ('key', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.127659574468, -0.003975245065, 0.99951113827, 6.678655458446, -0.001883657583, -0.003975245065, 8.117521367521, -0.014113452012, 0.99826437705, 6.667384165276, -0.013154950753, -0.014113452012), ('ki', 8, 0.016985138004, 5.879583249613, (8, 0, 54.746736292428, 0.014294187022), 0.069221512566, 0.014948723624, 8.131914893617, 0.000280074084, 1.000034442531, 6.682046156411, 0.001507040382, 0.000280074084, 8.138228941685, 0.006594122152, 1.000810922071, 6.669663659895, -0.010875456134, 0.006594122152), ('label', 4, 0.008492569002, 6.879583249613, (4, 1, 21.711844291479, 0.005668888849), 0.040497356543, 0.00874560188, 8.127659574468, -0.003975245065, 0.99951113827, 6.679698490352, -0.000840625677, -0.003975245065, 8.104925053533, -0.026709766, 0.996715326427, 6.66652973132, -0.014009384709, -0.026709766), ('len', 8, 0.016985138004, 5.879583249613, (8, 2, 45.893385552654, 0.011982607194), 0.069221512566, 0.014948723624, 8.127659574468, -0.003975245065, 0.99951113827, 6.682046156411, 0.001507040382, -0.003975245065, 8.114470842333, -0.0171639772, 0.997889234135, 6.669663659895, -0.010875456134, -0.0171639772), ('math', 6, 0.012738853503, 6.294620748892, (6, 3, 29.530026109661, 0.007710189585), 0.055580874201, 0.012002961166, 8.1, -0.031634819533, 0.996109660574, 6.68109215425, 0.000553038221, -0.031634819533, 8.111827956989, -0.019806862544, 0.997564221343, 6.667022364246, -0.013516751783, -0.019806862544), ('max', 8, 0.016985138004, 5.879583249613, (8, 0, 54.746736292428, 0.014294187022), 0.069221512566, 0.014948723624, 8.127659574468, -0.003975245065, 0.99951113827, 6.682046156411, 0.001507040382, -0.003975245065, 8.066954643629, -0.064680175904, 0.992045858263, 6.669663659895, -0.010875456134, -0.064680175904), ('name', 6, 0.012738853503, 6.294620748892, (6, 1, 35.398528364586, 0.009242435604), 0.055580874201, 0.012002961166, 8.127659574468, -0.003975245065, 0.99951113827, 6.68109215425, 0.000553038221, -0.003975245065, 8.109677419355, -0.021957400178, 0.997299755748, 6.667022364246, -0.013516751783, -0.021957400178), ('open', 3, 0.006369426752, 7.294620748892, (3, 1, 15.52001740644, 0.004052223866), 0.032205387295, 0.006954910634, 8.125531914894, -0.006102904639, 0.99924948614, 6.678655458446, -0.001883657583, -0.006102904639, 8.117521367521, -0.014113452012, 0.99826437705, 6.667384165276, -0.013154950753, -0.014113452012), ('os', 5, 0.010615711253, 6.557655154725, (5, 3, 20.72001740644, 0.005409926216), 0.04825286817, 0.010420442483, 8.127659574468, -0.003975245065, 0.99951113827, 6.680474081792, -6.5034237e-05, -0.003975245065, 8.105150214592, -0.026484604941, 0.996743015946, 6.666460508509, -0.01407860752, -0.026484604941), ('out', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.125531914894, -0.006102904639, 0.99924948614, 6.678655458446, -0.001883657583, -0.006102904639, 8.102564102564, -0.029070716969, 0.996424984937, 6.667384165276, -0.013154950753, -0.029070716969), ('out_dir', 4, 0.008492569002, 6.879583249613, (4, 3, 13.876675369887, 0.003623152838), 0.040497356543, 0.00874560188, 8.097872340426, -0.033762479107, 0.995848008444, 6.679698490352, -0.000840625677, -0.033762479107, 8.107066381156, -0.024568438377, 0.996978659406, 6.66652973132, -0.014009384709, -0.024568438377), ('p', 12, 0.025477707006, 5.294620748892, (9, 4, 60.746736292428, 0.015860766656), 0.093501947624, 0.020192202127, 8.129787234043, -0.00184758549, 0.999772790401, 6.683359532279, 0.00282041625, -0.00184758549, 8.185185185185, 0.053550365652, 1.006585436612, 6.679539369755, -0.000999746274, 0.053550365652), ('path', 9, 0.019108280255, 5.70965824817, (9, 2, 51.936727589208, 0.013560503287), 0.075623570382, 0.016331279268, 8.131914893617, 0.000280074084, 1.000034442531, 6.682430857406, 0.001891741376, 0.000280074084, 8.142857142857, 0.011222323324, 1.001380082059, 6.671618171492, -0.008920944537, 0.011222323324), ('payload', 6, 0.012738853503, 6.294620748892, (6, 0, 41.060052219321, 0.010720640266), 0.055580874201, 0.012002961166, 8.127659574468, -0.003975245065, 0.99951113827, 6.68109215425, 0.000553038221, -0.003975245065, 8.118279569892, -0.01335524964, 0.998357618125, 6.667022364246, -0.013516751783, -0.01335524964), ('payload_kg', 5, 0.010615711253, 6.557655154725, (5, 0, 34.216710182768, 0.008933866888), 0.04825286817, 0.010420442483, 8.129787234043, -0.00184758549, 0.999772790401, 6.680474081792, -6.5034237e-05, -0.00184758549, 8.128755364807, -0.002879454726, 0.999645894732, 6.666460508509, -0.01407860752, -0.002879454726), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.119658119658, -0.011976699875, 0.998527147352, 6.667384165276, -0.013154950753, -0.011976699875), ('q', 6, 0.012738853503, 6.294620748892, (6, 1, 37.216710182768, 0.009717156706), 0.055580874201, 0.012002961166, 8.134042553191, 0.002407733659, 1.000296094661, 6.68109215425, 0.000553038221, 0.002407733659, 8.098924731183, -0.03271008835, 0.995977427777, 6.667022364246, -0.013516751783, -0.03271008835), ('qd', 6, 0.012738853503, 6.294620748892, (6, 0, 41.060052219321, 0.010720640266), 0.055580874201, 0.012002961166, 8.134042553191, 0.002407733659, 1.000296094661, 6.68109215425, 0.000553038221, 0.002407733659, 8.133333333333, 0.0016985138, 1.000208877285, 6.667022364246, -0.013516751783, 0.0016985138), ('qdes', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.131914893617, 0.000280074084, 1.000034442531, 6.678655458446, -0.001883657583, 0.000280074084, 8.119658119658, -0.011976699875, 0.998527147352, 6.667384165276, -0.013154950753, -0.011976699875), ('qq', 4, 0.008492569002, 6.879583249613, (4, 1, 22.730026109661, 0.005934732666), 0.040497356543, 0.00874560188, 8.131914893617, 0.000280074084, 1.000034442531, 6.679698490352, -0.000840625677, 0.000280074084, 8.107066381156, -0.024568438377, 0.996978659406, 6.66652973132, -0.014009384709, -0.024568438377), ('r', 18, 0.03821656051, 4.70965824817, (13, 11, 70.797333649814, 0.018484943512), 0.124757439597, 0.026941978229, 8.134042553191, 0.002407733659, 1.000296094661, 6.684648850409, 0.00410973438, 0.002407733659, 8.238410596026, 0.106775776494, 1.013130911417, 6.70263625353, 0.022097137501, 0.106775776494), ('rows', 18, 0.03821656051, 4.70965824817, (17, 6, 94.517074135612, 0.024678087242), 0.124757439597, 0.026941978229, 8.131914893617, 0.000280074084, 1.000034442531, 6.684648850409, 0.00410973438, 0.000280074084, 8.218543046358, 0.086908226825, 1.01068766967, 6.70263625353, 0.022097137501, 0.086908226825), ('run_step', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.117521367521, -0.014113452012, 0.99826437705, 6.667384165276, -0.013154950753, -0.014113452012), ('series', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.125531914894, -0.006102904639, 0.99924948614, 6.678655458446, -0.001883657583, -0.006102904639, 8.09188034188, -0.039754477653, 0.995111133427, 6.667384165276, -0.013154950753, -0.039754477653), ('sqrt', 3, 0.006369426752, 7.294620748892, (3, 2, 12.843342036554, 0.003353353012), 0.032205387295, 0.006954910634, 8.127659574468, -0.003975245065, 0.99951113827, 6.678655458446, -0.001883657583, -0.003975245065, 8.111111111111, -0.020523708422, 0.997476066144, 6.667384165276, -0.013154950753, -0.020523708422), ('ss', 3, 0.006369426752, 7.294620748892, (3, 0, 20.530026109661, 0.005360320133), 0.032205387295, 0.006954910634, 8.155319148936, 0.023684329403, 1.002912615966, 6.678655458446, -0.001883657583, 0.023684329403, 8.119658119658, -0.011976699875, 0.998527147352, 6.667384165276, -0.013154950753, -0.011976699875), ('stats', 4, 0.008492569002, 6.879583249613, (4, 1, 22.930026109661, 0.005986951987), 0.040497356543, 0.00874560188, 8.127659574468, -0.003975245065, 0.99951113827, 6.679698490352, -0.000840625677, -0.003975245065, 8.130620985011, -0.001013834522, 0.999875322178, 6.66652973132, -0.014009384709, -0.001013834522), ('sum', 7, 0.014861995754, 6.072228327555, (7, 3, 36.373368146214, 0.009496962962), 0.062553366486, 0.013508704919, 8.129787234043, -0.00184758549, 0.999772790401, 6.681606143442, 0.001067027413, -0.00184758549, 8.077586206897, -0.054048612636, 0.993353290718, 6.668113963956, -0.012425152073, -0.054048612636), ('t', 9, 0.019108280255, 5.70965824817, (9, 1, 56.946736292428, 0.014868599554), 0.075623570382, 0.016331279268, 8.129787234043, -0.00184758549, 0.999772790401, 6.682430857406, 0.001891741376, -0.00184758549, 8.177489177489, 0.045854357956, 1.005639008511, 6.671618171492, -0.008920944537, 0.045854357956), ('tau', 8, 0.016985138004, 5.879583249613, (7, 2, 44.726718885988, 0.011677994487), 0.069221512566, 0.014948723624, 8.131914893617, 0.000280074084, 1.000034442531, 6.682046156411, 0.001507040382, 0.000280074084, 8.120950323974, -0.010684495559, 0.998686058118, 6.669663659895, -0.010875456134, -0.010684495559), ('taus', 4, 0.008492569002, 6.879583249613, (4, 0, 27.373368146214, 0.007147093511), 0.040497356543, 0.00874560188, 8.1, -0.031634819533, 0.996109660574, 6.679698490352, -0.000840625677, -0.031634819533, 8.117773019272, -0.013861800261, 0.998295324302, 6.66652973132, -0.014009384709, -0.013861800261), ('tip', 3, 0.006369426752, 7.294620748892, (3, 1, 15.186684073107, 0.003965191664), 0.032205387295, 0.006954910634, 8.129787234043, -0.00184758549, 0.999772790401, 6.678655458446, -0.001883657583, -0.00184758549, 8.162393162393, 0.03075834286, 1.003782553391, 6.667384165276, -0.013154950753, 0.03075834286), ('track', 4, 0.008492569002, 6.879583249613, (4, 0, 27.373368146214, 0.007147093511), 0.040497356543, 0.00874560188, 8.129787234043, -0.00184758549, 0.999772790401, 6.679698490352, -0.000840625677, -0.00184758549, 8.117773019272, -0.013861800261, 0.998295324302, 6.66652973132, -0.014009384709, -0.013861800261), ('w', 3, 0.006369426752, 7.294620748892, (3, 1, 16.436684073107, 0.004291562421), 0.032205387295, 0.006954910634, 8.153191489362, 0.021556669829, 1.002650963835, 6.678655458446, -0.001883657583, 0.021556669829, 8.130341880342, -0.001292939191, 0.999840998862, 6.667384165276, -0.013154950753, -0.001292939191), ('x', 18, 0.03821656051, 4.70965824817, (13, 9, 83.456744995648, 0.021790272845), 0.124757439597, 0.026941978229, 8.134042553191, 0.002407733659, 1.000296094661, 6.684648850409, 0.00410973438, 0.002407733659, 8.247240618102, 0.115605798569, 1.014216796639, 6.70263625353, 0.022097137501, 0.115605798569)], (63, (-0.000152549477, -0.011976699875, -0.064680175904, 0.115605798569), (-0.001813813116, -0.00184758549, -0.033762479107, 0.038577946425)), ((0, 36, 5, 5, 15, 2), ([], ['INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'T_END', 'abs', 'ap', 'args', 'err', 'f', 'fig', 'gazebo', 'inertia', 'key', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'payload', 'plant_coeffs', 'q', 'qdes', 'qq', 'run_step', 'series', 'sqrt', 'ss', 'sum', 'tau', 'taus', 'track'], ['DT', 'ctl', 'payload_kg', 'stats', 'w'], ['c', 'default', 'join', 'ki', 'qd'], ['Q_START', 'Q_STEP', '_', 'ax', 'axes', 'bench', 'col', 'e', 'float', 'k', 'p', 'path', 'rows', 't', 'tip'], ['r', 'x']), [('r', 18, 4.70965824817, 70.797333649814, 0.106775776494, 0.002407733659), ('rows', 18, 4.70965824817, 94.517074135612, 0.086908226825, 0.000280074084), ('x', 18, 4.70965824817, 83.456744995648, 0.115605798569, 0.002407733659), ('_', 15, 4.972692654004, 79.133420365535, 0.061347636607, 0.002407733659), ('p', 12, 5.294620748892, 60.746736292428, 0.053550365652, -0.00184758549), ('axes', 9, 5.70965824817, 52.085212437693, 0.045854357956, -0.02525184081), ('col', 9, 5.70965824817, 52.085212437693, 0.045854357956, -0.023124181235), ('path', 9, 5.70965824817, 51.936727589208, 0.011222323324, 0.000280074084), ('t', 9, 5.70965824817, 56.946736292428, 0.045854357956, -0.00184758549), ('ki', 8, 5.879583249613, 54.746736292428, 0.006594122152, 0.000280074084)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 20.530026109661, -0.014113452012, -0.00184758549), ('KD', 3, 7.294620748892, 20.530026109661, -0.014113452012, -0.00184758549), ('KI_PID', 3, 7.294620748892, 20.530026109661, -0.014113452012, -0.00184758549), ('KP', 3, 7.294620748892, 20.530026109661, -0.014113452012, -0.00184758549), ('T_END', 3, 7.294620748892, 20.530026109661, -0.011976699875, -0.00184758549), ('abs', 3, 7.294620748892, 20.530026109661, -0.020523708422, 0.025811988978), ('ax', 3, 7.294620748892, 20.530026109661, 0.011527573629, 0.025811988978), ('c', 3, 7.294620748892, 20.530026109661, 0.009390821493, -0.027379500384), ('default', 3, 7.294620748892, 20.530026109661, 0.007254069356, 0.025811988978), ('err', 3, 7.294620748892, 20.530026109661, -0.011976699875, -0.006102904639)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-zstd inventory")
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
