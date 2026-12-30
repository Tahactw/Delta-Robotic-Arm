import ast,collections,math,os,unittest
# Distinct case-sensitively; rANS quantized-frequency profile.
# Variant note: dis-merged pinned literally as f_i<2 merged, as stated.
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
 base=Brans0/N if N else 0.0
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
 ideal=[-math.log2(q0[t]/M0) for t in x]
 sb=sorted(ideal)
 def q7(q):
  if not sb: return 0.0
  h=(len(sb)-1)*q; lo=int(math.floor(h)); hi=min(lo+1,len(sb)-1)
  return sb[lo]+(h-lo)*(sb[hi]-sb[lo])
 deciles=[r12(q7(q/10)) for q in range(1,10)]
 bands=[(0,1),(1,2),(2,4),(4,6),(6,8),(8,10),(10,None)]
 band_rows=[]
 for lo,hi in bands:
  c=sum(1 for b in ideal if b>=lo and (hi is None or b<hi))
  band_rows.append((lo,hi,c,r12(c/N) if N else 0.0))
 errs={v:abs(q0[v]/M0-ps[v]) for v in freq}
 rel={v:errs[v]/ps[v] if ps[v] else 0.0 for v in freq}
 max_abs_id=max(errs,key=lambda v:(errs[v],v)) if errs else None
 max_rel_id=max(rel,key=lambda v:(rel[v],v)) if rel else None
 Hq=-sum((q0[v]/M0)*math.log2(q0[v]/M0) for v in freq)
 kl_pq=sum(ps[v]*math.log2(ps[v]/(q0[v]/M0)) for v in freq)
 kl_qp=sum((q0[v]/M0)*math.log2((q0[v]/M0)/ps[v]) for v in freq)
 js=0.5*sum(ps[v]*math.log2(ps[v]/((ps[v]+q0[v]/M0)/2)) for v in freq)+0.5*sum((q0[v]/M0)*math.log2((q0[v]/M0)/((ps[v]+q0[v]/M0)/2)) for v in freq)
 emit_counts=[r[5] for r in rrecs0]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  M0,int(math.log2(M0)),cross0,cross0-Hbits,cross0/Hbits if Hbits else 0.0,
  Hbits/cross0 if cross0 else 0.0,Hq,
  sum(errs.values()),math.sqrt(sum(e*e for e in errs.values())),
  kl_pq,kl_qp,js,errs[max_abs_id] if max_abs_id else 0.0,
  rel[max_rel_id] if max_rel_id else 0.0,
  sum(1 for v in freq if q0[v]==1),
  xfin0,E0,E0+4,Brans0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,
  math.log2(xfin0/(1<<23))+8*E0,
  (math.log2(xfin0/(1<<23))+8*E0)/N if N else 0.0,
  E0/N if N else 0.0,
  sum(1 for c in emit_counts if c==0),sum(1 for c in emit_counts if c==0)/N if N else 0.0,
  sum(1 for c in emit_counts if c==1),sum(1 for c in emit_counts if c==1)/N if N else 0.0,
  sum(1 for c in emit_counts if c>=2),sum(1 for c in emit_counts if c>=2)/N if N else 0.0,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N,
  Bdmc0/N if N else 0.0,len(states0)))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0,Bppm0,Bctw0,Brep0,Bdmc0)
 comp_rows=[tuple(r12(v) for v in (Brans0-Tx,Brans0/Tx if Tx else 0.0,Tx-Brans0)) for Tx in totals]
 ranked_q=sorted(freq,key=lambda v:(-freq[v],v))
 dist=(stats(ideal),deciles,band_rows,
  [(v,freq[v],q0[v],r12(q0[v]/M0),r12(ps[v])) for v in ranked_q[:10]],
  [(v,freq[v],q0[v],r12(q0[v]/M0),r12(ps[v])) for v in sorted(freq,key=lambda v:(freq[v],v))[:10]],
  max_abs_id,max_rel_id,dec_ok0,dec_state0,dec_cons0)
 cw_top=(rrecs0[:10],rrecs0[-10:])
 cw_bot=()
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  cum=sum(ideal[:k])
  row=[k,cum,cum/k if k else 0.0]
  row+=[cum/k-prev,(cum/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cum/k
 merges=pref
 def var_row(seq,**kw):
  cr2,B2,E2,xf2,_,_,_,_,ok2,_,_,M2=rans(seq,**kw)
  n=len(seq)
  return tuple(r12(v) for v in (cr2,B2/n if n else 0.0,E2,xf2,M2,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,M=256),var_row(x,M=1024),var_row(x,M=16384),
  var_row(x,M=65536),var_row(x,alloc="pure"),
  var_row(x,alpha_order="freq"),var_row(x,forward=True),
  var_row(x,L=1<<16),var_row(x,L=1<<20),var_row(x,L=1<<26),
  var_row(x,flush=None),var_row(x,flush=8),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Brans0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Brans0/(2*N) if N else 0.0))]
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
  cr2,B2,E2,xf2,_,_,_,_,ok2,_,_,M2=rans(seq2)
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
 ent_comps=[(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   r12(ib/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib/sum(ideal) if ideal else 0.0)),r12(ib/(k*obs)) if obs else 0.0,r12(sum(q0[v] for v in ids_k)/len(ids_k)) if ids_k else 0.0))
  _cum_cov[0]+=ib/sum(ideal) if ideal else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(ideal[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/sum(ideal)) if ideal else 0.0,r12(_cum_cov[0]+(ib_g/sum(ideal) if ideal else 0.0)),r12(ib_g/gttok) if gttok else 0.0,r12(sum(q0[v] for v in ids_g)/len(ids_g)) if ids_g else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   cr2,B2,E2,xf2,_,_,_,_,ok2,_,_,M2=rans(seq2)
   return Hb2,B2/N2 if N2 else 0.0,cr2,E2,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(q0[v],r12(-math.log2(q0[v]/M0)),r12(f*(-math.log2(q0[v]/M0))),r12(f*(-math.log2(q0[v]/M0))/sum(ideal)) if ideal else 0.0),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-cross0),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-cross0),r12(At),r12(Rt)))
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 4096, 12, 6.68120540572, 0.00066628969, 1.000099735916, 0.99990027403, 6.711219252534, 0.022847623076, 0.002904677985, 0.00066628969, 0.000680458057, 0.000168281254, 0.00110718551, 0.14990234375, 0, 60376596, 393, 397, 3176, 6.743099787686, 0.062560671657, 1.009364614228, 0.990722268152, 3146.847486084986, 6.681204853684, 0.834394904459, 83, 0.176220806794, 383, 0.813163481953, 5, 0.010615711253, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21), [(-592, 0.842887473461, 592), (-592, 0.842887473461, 592), (20.0, 1.006337135615, -20.0), (29.466076350301, 1.009364614228, -29.466076350301), (27.466076350301, 1.008723449395, -27.466076350301), (-1073, 0.74746999294, 1073), (220.866962991302, 1.07474010822, -220.866962991302), (-69.925396071445, 0.978457485142, 69.925396071445), (-16.518211747416, 0.994825961623, 16.518211747416), (-288, 0.916859122402, 288), (-929.6363548885, 0.77357070268, 929.6363548885)], ((6.68120540572, 6.573735245298, 1.198515339367, 4.752072486556, 8.830074998558), [4.752072486556, 5.733213459305, 5.91253715875, 6.327574658029, 6.573735245298, 6.870716983055, 7.299560281859, 7.830074998558, 8.678071905113], [(0, 1, 0, 0.0), (1, 2, 0, 0.0), (2, 4, 0, 0.0), (4, 6, 149, 0.316348195329), (6, 8, 270, 0.573248407643), (8, 10, 52, 0.110403397028), (10, None, 0, 0.0)], [('r', 18, 152, 0.037109375, 0.03821656051), ('rows', 18, 152, 0.037109375, 0.03821656051), ('x', 18, 152, 0.037109375, 0.03821656051), ('_', 15, 127, 0.031005859375, 0.031847133758), ('p', 12, 102, 0.02490234375, 0.025477707006), ('axes', 9, 77, 0.018798828125, 0.019108280255), ('col', 9, 77, 0.018798828125, 0.019108280255), ('path', 9, 77, 0.018798828125, 0.019108280255), ('t', 9, 77, 0.018798828125, 0.019108280255), ('ki', 8, 68, 0.0166015625, 0.016985138004)], [('ArgumentParser', 1, 10, 0.00244140625, 0.002123142251), ('DictReader', 1, 10, 0.00244140625, 0.002123142251), ('FeedforwardParams', 1, 10, 0.00244140625, 0.002123142251), ('TorqueController', 1, 10, 0.00244140625, 0.002123142251), ('__file__', 1, 10, 0.00244140625, 0.002123142251), ('__name__', 1, 10, 0.00244140625, 0.002123142251), ('action', 1, 10, 0.00244140625, 0.002123142251), ('alpha', 1, 10, 0.00244140625, 0.002123142251), ('append', 1, 10, 0.00244140625, 0.002123142251), ('argparse', 1, 9, 0.002197265625, 0.002123142251)], 'x', 'append', False, 1, 393), ([(471, 'main', 18, 1980, 8388608, 0, 1908873162), (470, '__name__', 10, 490, 1908873162, 2, 11928049), (469, 'indent', 18, 1498, 11928049, 1, 10601955), (468, 'out', 26, 2273, 10601955, 0, 1670215918), (467, 'json', 18, 1649, 1670215918, 1, 1484637809), (466, 'dumps', 9, 1078, 1484637809, 2, 10310710), (465, 'print', 9, 2705, 10310710, 1, 18332306), (464, 'dpi', 9, 1060, 18332306, 1, 32588842), (463, 'args', 51, 618, 32588842, 1, 10224238), (462, 'out_dir', 35, 2299, 10224238, 0, 1196529918)], [(10, 'KI_PID', 26, 169, 1793757208, 1, 1103847613), (9, 'KD', 26, 143, 1103847613, 1, 679288987), (8, 'KP', 26, 195, 679288987, 1, 418021587), (7, '__file__', 10, 480, 418021587, 1, 668832230), (6, 'os', 43, 2230, 668832230, 1, 248867029), (5, 'path', 77, 2463, 248867029, 1, 51714474), (4, 'dirname', 9, 1051, 51714474, 1, 91935775), (3, 'sys', 9, 3569, 91935775, 1, 163442167), (2, 'path', 77, 2463, 163442167, 1, 33962437), (1, 'insert', 9, 1551, 33962437, 1, 60376596)]), (), (), (), [(1, 8.830074998558, 8.830074998558, 0.0, 0.0), (2, 14.563288457863, 7.281644228931, -1.548430769626, 0.824641266368), (4, 32.223438454978, 8.055859613745, 0.774215384813, 1.106324253214), (8, 60.508019346553, 7.563502418319, -0.492357195425, 0.938882103334), (16, 117.838877075626, 7.364929817227, -0.198572601092, 0.973745945977), (32, 231.894490924869, 7.246702841402, -0.118226975824, 0.983947304488), (64, 451.20827866162, 7.050129354088, -0.196573487314, 0.972874079203), (128, 896.158818628504, 7.001240770535, -0.048888583553, 0.993065576375), (256, 1681.311676505296, 6.567623736349, -0.433617034186, 0.938065687441), (471, 3146.847746093919, 6.68120540572, 0.113581669371, 1.017294180351)], [(6.827442248171, 6.87898089172, 401, 1775214956, 256, 0.135881104034, 1.020151133501), (6.696707236903, 6.76008492569, 394, 37208461, 1024, 0.016985138004, 1.002518891688), (6.680613809365, 6.743099787686, 393, 49911849, 16384, 0.0, 1.0), (6.680543884083, 6.743099787686, 393, 47997065, 65536, 0.0, 1.0), (6.68069741714, 6.743099787686, 393, 51152388, 4096, 0.0, 1.0), (6.68120540572, 6.743099787686, 393, 60362494, 4096, 0.0, 1.0), (6.68120540572, 6.743099787686, 393, 60368841, 4096, 0.0, 1.0), (6.68120540572, 6.743099787686, 393, 431639, 4096, 0.0, 1.0), (6.68120540572, 6.743099787686, 393, 7583253, 4096, 0.0, 1.0), (6.68120540572, 6.743099787686, 393, 483165712, 4096, 0.0, 1.0), (6.68120540572, 6.730037125446, 393, 60376596, 4096, -0.01306266224, 0.99806281048), (6.68120540572, 6.811040339703, 393, 60376596, 4096, 0.067940552017, 1.010075566751), (6.68120540572, 6.743099787686, 393, 60368841, 4096, 0.0, 1.0), (6.051483897517, 6.114649681529, 356, 39866451, 4096, -0.628450106157, 0.906801007557), (6.239045405566, 6.300715990453, 326, 599853476, 4096, -0.442383797232, 0.934394594302), (6.051483897517, 6.114649681529, 356, 39866451, 4096, -0.628450106157, 0.906801007557), (4.665668899994, 4.72186836518, 274, 387521297, 4096, -2.021231422505, 0.700251889169), (6.241839325592, 6.301486199575, 367, 125630582, 4096, -0.44161358811, 0.934508816121), (6.696289971588, 6.76008492569, 394, 32458479, 4096, 0.016985138004, 1.002518891688)], 0.589523980963135, [], [(6.745762711864, 0.002662924179, 1.000394910985, 6.68880669818, 394), (6.740425531915, -0.002674255771, 0.999603408543, 6.673448889246, 392)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(2.03631089435, 1.304812360048, 1.973750222693, 1.292706660859, 32.5245287396), (14.319460883971, 3.143458878882, 14.256900212314, 3.114294710327, 228.714445494814), (0.67402563981, 1.100893899145, 0.611464968153, 1.090680100756, 10.765726566626), (-5.761218521549, 0.137611737393, -5.823779193206, 0.136335012594, -92.019798106057), (0.097631184921, 1.014614267385, 0.035070513264, 1.005200948283, 1.559392668698), (0.211022234441, 1.031587605547, 0.148461562784, 1.022016812365, 3.370506315031), (-4.72300196104, 0.293020835743, -4.785562632696, 0.290302267003, -75.437112007429), (-0.406371309217, 0.939170880949, -0.468931980873, 0.930457505355, -6.490676527949), (-5.850030641453, 0.124317582781, -5.91259131311, 0.123164197584, -93.438330194769), (2.340692306476, 1.350374762549, 2.27813163482, 1.337846347607, 37.386194025569), (-1.401805974009, 0.790165741168, -1.464366645665, 0.782834795306, -22.390038188911), (0.020097826646, 1.003008413887, -0.042462845011, 0.993702770781, 0.321008124136), (-6.660441289383, 0.003008413887, -6.72300196104, 0.002980502629, -106.382436363733), (0.359800586731, 1.053858016618, 0.297239915074, 1.044080604534, 5.746835886469), (1.319460883971, 1.197508144336, 1.256900212314, 1.186397984887, 21.074799315058), (0.0, 1.0, -0.062560671657, 0.990722268152, 0.0), (0.004246284501, 1.000635620034, -0.058314387156, 0.991351991074, 0.067822847029), (0.511115333778, 1.076508096862, 0.448554662122, 1.066520543407, 8.163677466366), (-0.68696923549, 0.897168593199, -0.749529907147, 0.888844903569, -10.972465307198), (0.293366919456, 1.043913659416, 0.2308062478, 1.034228508411, 4.685738719751), (-0.194147930854, 0.97093828395, -0.25670860251, 0.96193017891, -3.100985205304), (0.184701840492, 1.027647744783, 0.122141168835, 1.018113504572, 2.950109600651), (0.094970887194, 1.014216051361, 0.032410215537, 1.0048064268, 1.516901647258), (0.0, 1.0, -0.062560671657, 0.990722268152, 0.0), (0.167156380737, 1.025021390914, 0.104595709081, 1.01551151731, 2.669868596382), (-0.528159700629, 0.920940557123, -0.590720372285, 0.912396317586, -8.435914874227), (0.369726898004, 1.055343871442, 0.307166226347, 1.045552673995, 5.905381714205), (-0.201175666464, 0.969886312621, -0.26373633812, 0.960887967489, -3.213234169575), (0.047923549253, 1.007173605067, -0.014637122403, 0.997829318435, 0.765448370049), (-0.054750609422, 0.991804462414, -0.117311281079, 0.982602766565, -0.874492089886), (-0.187221477956, 0.971975094419, -0.249782149613, 0.96295737013, -2.990353956927), (0.234595678216, 1.035116279411, 0.172035006559, 1.025512748139, 3.747027970772), (0.223602416104, 1.033470714297, 0.161041744447, 1.023882450137, 3.57144050498), (0.202547144894, 1.030318981953, 0.139986473237, 1.02075995872, 3.235139807732), (0.309166334236, 1.0462786504, 0.24660566258, 1.036571557643, 4.938091403963), (0.258236513792, 1.038655041054, 0.195675842136, 1.0290186781, 4.124626027272), (0.325021341142, 1.048651962888, 0.262460669485, 1.038922851174, 5.191332021197), (-6.61793064872, 0.009371768688, -6.680491320376, 0.009284819932, -105.703444487869), (0.32299278514, 1.048348311346, 0.260432113483, 1.03862201683, 5.158931355778), (-6.660801648883, 0.002954472207, -6.72336232054, 0.002927061406, -106.388192126743), (-5.257581542286, 0.21300041045, -5.320142213943, 0.211024249759, -83.975567015498), (-0.488853417947, 0.926824256328, -0.551414089603, 0.918225429407, -7.808103902784), (-6.625404273702, 0.00825305284, -6.687964945359, 0.008176483229, -105.822815322258)], [(86.674731810364, 1.844986645807, 82.128831883683, 1.766690966201), (84.606549992182, 1.824824068076, 80.060650065502, 1.747384027577), (105.071742243639, 2.024337972477, 100.525842316958, 1.938431162437), (161.065836104842, 2.570220960155, 156.519936178162, 2.461148519294), (116.089876458517, 2.131753087342, 111.543976531837, 2.04128790316), (74.424731810364, 1.725562146938, 69.878831883683, 1.65233448358), (74.424731810364, 1.725562146938, 69.878831883683, 1.65233448358), (96.314328413336, 1.938962482021, 91.768428486656, 1.856678750805), (116.297198720966, 2.133774259366, 111.751298794286, 2.043223302727), (69.24632439307, 1.675078170549, 64.70042446639, 1.603992895187), (62.66816856454, 1.610948132728, 58.12226863786, 1.542584343131), (-78.854168893791, 0.231255542535, -83.400068820471, 0.221441753418), (-95.80186572915, 0.066033485264, -100.34776565583, 0.063231222919), (-102.263166278808, 0.003042662392, -106.809066205489, 0.002913540958)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.145477604581, 0.145477604581, 8.803766770846, 9.173076923077), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.15924659861, 0.304724203191, 7.830074998558, 18.0), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.160055299807, 0.464779502998, 7.299560281859, 26.0), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.104801516246, 0.569581019244, 6.870716983055, 35.0), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.041779811263, 0.611360830507, 6.573735245298, 43.0), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.096516771097, 0.707877601604, 6.327574658029, 51.0), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.040661419877, 0.748539021481, 6.093109404391, 60.0), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.060124036606, 0.808663058087, 5.91253715875, 68.0), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.065588074539, 0.874251132626, 5.733213459305, 77.0), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.874251132626, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.125748867374, 1.0, 4.88533999838, 137.0)], [('DT', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387), 0.055580874201, 0.012002961166, 6.740425531915, -0.002674255771, 0.999603408543, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 392, -0.002674255771, 6.72688172043, -0.016218067256, 0.997594864711, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 387, -0.016218067256), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('KD', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('KI_PID', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('KP', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('Q_START', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (43, 6.573735245298, 32.86867622649, 0.010444952816), 0.04825286817, 0.010420442483, 6.740425531915, -0.002674255771, 0.999603408543, 6.680474081792, -6.5034237e-05, 6.681100527114, -0.000104878606, 392, -0.002674255771, 6.729613733906, -0.01348605378, 0.998000021621, 6.666460508509, -0.01407860752, 6.667612269469, -0.01359313625, 388, -0.01348605378), ('T_END', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('_', 15, 0.031847133758, 4.972692654004, (127, 5.011315313228, 75.169729698418, 0.023887310656), 0.109770952004, 0.023705573059, 6.740425531915, -0.002674255771, 0.999603408543, 6.684071421262, 0.003532305233, 6.684693356709, 0.003487950989, 392, -0.002674255771, 6.754385964912, 0.011286177227, 1.00167373724, 6.690025040516, 0.009485924487, 6.691257711293, 0.010052305573, 381, 0.011286177227), ('abs', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('ap', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('args', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387), 0.055580874201, 0.012002961166, 6.740425531915, -0.002674255771, 0.999603408543, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 392, -0.002674255771, 6.72688172043, -0.016218067256, 0.997594864711, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 387, -0.016218067256), ('ax', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('axes', 9, 0.019108280255, 5.70965824817, (77, 5.733213459305, 51.598921133746, 0.016397018635), 0.075623570382, 0.016331279268, 6.740425531915, -0.002674255771, 0.999603408543, 6.682430857406, 0.001891741376, 6.68309027464, 0.00188486892, 392, -0.002674255771, 6.735930735931, -0.007169051755, 0.998936831431, 6.671618171492, -0.008920944537, 6.672557406842, -0.008647998877, 385, -0.007169051755), ('bench', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('c', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('col', 9, 0.019108280255, 5.70965824817, (77, 5.733213459305, 51.598921133746, 0.016397018635), 0.075623570382, 0.016331279268, 6.740425531915, -0.002674255771, 0.999603408543, 6.682430857406, 0.001891741376, 6.68309027464, 0.00188486892, 392, -0.002674255771, 6.735930735931, -0.007169051755, 0.998936831431, 6.671618171492, -0.008920944537, 6.672557406842, -0.008647998877, 385, -0.007169051755), ('ctl', 5, 0.010615711253, 6.557655154725, (43, 6.573735245298, 32.86867622649, 0.010444952816), 0.04825286817, 0.010420442483, 6.740425531915, -0.002674255771, 0.999603408543, 6.680474081792, -6.5034237e-05, 6.681100527114, -0.000104878606, 392, -0.002674255771, 6.729613733906, -0.01348605378, 0.998000021621, 6.666460508509, -0.01407860752, 6.667612269469, -0.01359313625, 388, -0.01348605378), ('default', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('e', 7, 0.014861995754, 6.072228327555, (60, 6.093109404391, 42.65176583074, 0.013553806626), 0.062553366486, 0.013508704919, 6.740425531915, -0.002674255771, 0.999603408543, 6.681606143442, 0.001067027413, 6.682231174251, 0.001025768532, 392, -0.002674255771, 6.724137931034, -0.018961856651, 0.997187961435, 6.668113963956, -0.012425152073, 6.668783660664, -0.012421745056, 386, -0.018961856651), ('err', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('f', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387), 0.055580874201, 0.012002961166, 6.740425531915, -0.002674255771, 0.999603408543, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 392, -0.002674255771, 6.72688172043, -0.016218067256, 0.997594864711, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 387, -0.016218067256), ('fig', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('float', 7, 0.014861995754, 6.072228327555, (60, 6.093109404391, 42.65176583074, 0.013553806626), 0.062553366486, 0.013508704919, 6.740425531915, -0.002674255771, 0.999603408543, 6.681606143442, 0.001067027413, 6.682231174251, 0.001025768532, 392, -0.002674255771, 6.724137931034, -0.018961856651, 0.997187961435, 6.668113963956, -0.012425152073, 6.668783660664, -0.012421745056, 386, -0.018961856651), ('gazebo', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('inertia', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('join', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('k', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('key', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('ki', 8, 0.016985138004, 5.879583249613, (68, 5.91253715875, 47.300297269997, 0.015031009152), 0.069221512566, 0.014948723624, 6.740425531915, -0.002674255771, 0.999603408543, 6.682046156411, 0.001507040382, 6.682669201273, 0.001463795554, 392, -0.002674255771, 6.738660907127, -0.004438880558, 0.999341715131, 6.669663659895, -0.010875456134, 6.670419854611, -0.010785551109, 386, -0.004438880558), ('label', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('len', 8, 0.016985138004, 5.879583249613, (68, 5.91253715875, 47.300297269997, 0.015031009152), 0.069221512566, 0.014948723624, 6.740425531915, -0.002674255771, 0.999603408543, 6.682046156411, 0.001507040382, 6.682669201273, 0.001463795554, 392, -0.002674255771, 6.738660907127, -0.004438880558, 0.999341715131, 6.669663659895, -0.010875456134, 6.670419854611, -0.010785551109, 386, -0.004438880558), ('math', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387), 0.055580874201, 0.012002961166, 6.740425531915, -0.002674255771, 0.999603408543, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 392, -0.002674255771, 6.72688172043, -0.016218067256, 0.997594864711, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 387, -0.016218067256), ('max', 8, 0.016985138004, 5.879583249613, (68, 5.91253715875, 47.300297269997, 0.015031009152), 0.069221512566, 0.014948723624, 6.740425531915, -0.002674255771, 0.999603408543, 6.682046156411, 0.001507040382, 6.682669201273, 0.001463795554, 392, -0.002674255771, 6.738660907127, -0.004438880558, 0.999341715131, 6.669663659895, -0.010875456134, 6.670419854611, -0.010785551109, 386, -0.004438880558), ('name', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387), 0.055580874201, 0.012002961166, 6.740425531915, -0.002674255771, 0.999603408543, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 392, -0.002674255771, 6.72688172043, -0.016218067256, 0.997594864711, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 387, -0.016218067256), ('open', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('os', 5, 0.010615711253, 6.557655154725, (43, 6.573735245298, 32.86867622649, 0.010444952816), 0.04825286817, 0.010420442483, 6.740425531915, -0.002674255771, 0.999603408543, 6.680474081792, -6.5034237e-05, 6.681100527114, -0.000104878606, 392, -0.002674255771, 6.729613733906, -0.01348605378, 0.998000021621, 6.666460508509, -0.01407860752, 6.667612269469, -0.01359313625, 388, -0.01348605378), ('out', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('out_dir', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('p', 12, 0.025477707006, 5.294620748892, (102, 5.327574658029, 63.930895896342, 0.020315852896), 0.093501947624, 0.020192202127, 6.740425531915, -0.002674255771, 0.999603408543, 6.683359532279, 0.00282041625, 6.683982303772, 0.002776898053, 392, -0.002674255771, 6.745098039216, 0.00199825153, 1.000296340199, 6.679539369755, -0.000999746274, 6.680581019833, -0.000624385887, 383, 0.00199825153), ('path', 9, 0.019108280255, 5.70965824817, (77, 5.733213459305, 51.598921133746, 0.016397018635), 0.075623570382, 0.016331279268, 6.740425531915, -0.002674255771, 0.999603408543, 6.682430857406, 0.001891741376, 6.68309027464, 0.00188486892, 392, -0.002674255771, 6.735930735931, -0.007169051755, 0.998936831431, 6.671618171492, -0.008920944537, 6.672557406842, -0.008647998877, 385, -0.007169051755), ('payload', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387), 0.055580874201, 0.012002961166, 6.740425531915, -0.002674255771, 0.999603408543, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 392, -0.002674255771, 6.72688172043, -0.016218067256, 0.997594864711, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 387, -0.016218067256), ('payload_kg', 5, 0.010615711253, 6.557655154725, (43, 6.573735245298, 32.86867622649, 0.010444952816), 0.04825286817, 0.010420442483, 6.740425531915, -0.002674255771, 0.999603408543, 6.680474081792, -6.5034237e-05, 6.681100527114, -0.000104878606, 392, -0.002674255771, 6.729613733906, -0.01348605378, 0.998000021621, 6.666460508509, -0.01407860752, 6.667612269469, -0.01359313625, 388, -0.01348605378), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('q', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387), 0.055580874201, 0.012002961166, 6.740425531915, -0.002674255771, 0.999603408543, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 392, -0.002674255771, 6.72688172043, -0.016218067256, 0.997594864711, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 387, -0.016218067256), ('qd', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387), 0.055580874201, 0.012002961166, 6.740425531915, -0.002674255771, 0.999603408543, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 392, -0.002674255771, 6.72688172043, -0.016218067256, 0.997594864711, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 387, -0.016218067256), ('qdes', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('qq', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('r', 18, 0.03821656051, 4.70965824817, (152, 4.752072486556, 85.537304758015, 0.027181901274), 0.124757439597, 0.026941978229, 6.740425531915, -0.002674255771, 0.999603408543, 6.684648850409, 0.00410973438, 6.685270268628, 0.004064862909, 392, -0.002674255771, 6.763796909492, 0.020697121806, 1.003069377951, 6.70263625353, 0.022097137501, 6.703687588724, 0.022482183005, 379, 0.020697121806), ('rows', 18, 0.03821656051, 4.70965824817, (152, 4.752072486556, 85.537304758015, 0.027181901274), 0.124757439597, 0.026941978229, 6.740425531915, -0.002674255771, 0.999603408543, 6.684648850409, 0.00410973438, 6.685270268628, 0.004064862909, 392, -0.002674255771, 6.763796909492, 0.020697121806, 1.003069377951, 6.70263625353, 0.022097137501, 6.703687588724, 0.022482183005, 379, 0.020697121806), ('run_step', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('series', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('sqrt', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('ss', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('stats', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('sum', 7, 0.014861995754, 6.072228327555, (60, 6.093109404391, 42.65176583074, 0.013553806626), 0.062553366486, 0.013508704919, 6.740425531915, -0.002674255771, 0.999603408543, 6.681606143442, 0.001067027413, 6.682231174251, 0.001025768532, 392, -0.002674255771, 6.724137931034, -0.018961856651, 0.997187961435, 6.668113963956, -0.012425152073, 6.668783660664, -0.012421745056, 386, -0.018961856651), ('t', 9, 0.019108280255, 5.70965824817, (77, 5.733213459305, 51.598921133746, 0.016397018635), 0.075623570382, 0.016331279268, 6.740425531915, -0.002674255771, 0.999603408543, 6.682430857406, 0.001891741376, 6.68309027464, 0.00188486892, 392, -0.002674255771, 6.735930735931, -0.007169051755, 0.998936831431, 6.671618171492, -0.008920944537, 6.672557406842, -0.008647998877, 385, -0.007169051755), ('tau', 8, 0.016985138004, 5.879583249613, (68, 5.91253715875, 47.300297269997, 0.015031009152), 0.069221512566, 0.014948723624, 6.740425531915, -0.002674255771, 0.999603408543, 6.682046156411, 0.001507040382, 6.682669201273, 0.001463795554, 392, -0.002674255771, 6.738660907127, -0.004438880558, 0.999341715131, 6.669663659895, -0.010875456134, 6.670419854611, -0.010785551109, 386, -0.004438880558), ('taus', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('tip', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('track', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687), 0.040497356543, 0.00874560188, 6.740425531915, -0.002674255771, 0.999603408543, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 392, -0.002674255771, 6.732334047109, -0.010765740577, 0.998403443384, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 389, -0.010765740577), ('w', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079), 0.032205387295, 0.006954910634, 6.740425531915, -0.002674255771, 0.999603408543, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 392, -0.002674255771, 6.735042735043, -0.008057052643, 0.998805141123, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 390, -0.008057052643), ('x', 18, 0.03821656051, 4.70965824817, (152, 4.752072486556, 85.537304758015, 0.027181901274), 0.124757439597, 0.026941978229, 6.740425531915, -0.002674255771, 0.999603408543, 6.684648850409, 0.00410973438, 6.685270268628, 0.004064862909, 392, -0.002674255771, 6.763796909492, 0.020697121806, 1.003069377951, 6.70263625353, 0.022097137501, 6.703687588724, 0.022482183005, 379, 0.020697121806)], (63, (-0.008351291364, -0.008057052643, -0.018961856651, 0.020697121806), (-0.002674255771, -0.002674255771, -0.002674255771, -0.002674255771)), ((0, 27, 31, 1, 4, 0), ([], ['DT', 'Q_START', 'Q_STEP', 'ap', 'args', 'bench', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'label', 'math', 'name', 'os', 'out_dir', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'stats', 'sum', 'taus', 'track'], ['INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'T_END', 'abs', 'ax', 'axes', 'c', 'col', 'default', 'err', 'gazebo', 'join', 'key', 'ki', 'len', 'max', 'open', 'out', 'path', 'plant_coeffs', 'qdes', 'run_step', 'series', 'sqrt', 'ss', 't', 'tau', 'tip', 'w'], ['p'], ['_', 'r', 'rows', 'x'], []), [('r', 18, 4.70965824817, 152, 0.020697121806, -0.002674255771), ('rows', 18, 4.70965824817, 152, 0.020697121806, -0.002674255771), ('x', 18, 4.70965824817, 152, 0.020697121806, -0.002674255771), ('_', 15, 4.972692654004, 127, 0.011286177227, -0.002674255771), ('p', 12, 5.294620748892, 102, 0.00199825153, -0.002674255771), ('axes', 9, 5.70965824817, 77, -0.007169051755, -0.002674255771), ('col', 9, 5.70965824817, 77, -0.007169051755, -0.002674255771), ('path', 9, 5.70965824817, 77, -0.007169051755, -0.002674255771), ('t', 9, 5.70965824817, 77, -0.007169051755, -0.002674255771), ('ki', 8, 5.879583249613, 68, -0.004438880558, -0.002674255771)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('KD', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('KI_PID', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('KP', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('T_END', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('abs', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('ax', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('c', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('default', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771), ('err', 3, 7.294620748892, 26, -0.008057052643, -0.002674255771)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-rans inventory")
 if any("identifier-rans" in t for t in md_texts): p.append("md identifier-rans anchor divergence")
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
  self.assertTrue(problems(src,["identifier-rans"]))
if __name__=="__main__": unittest.main()
