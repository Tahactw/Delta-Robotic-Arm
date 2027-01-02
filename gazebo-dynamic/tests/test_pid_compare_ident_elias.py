import ast,collections,math,os,unittest
# Distinct case-sensitively; Elias universal integer rank-coding profile.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 4068, 8.636942675159, 1.95640355913, 1.292851149458, 0.773484248685, 4285, 9.097664543524, 4589, 9.743099787686, 3637, 7.72186836518, 19345, 41.072186836518, 3, 41.072186836518, 29, 1907, 0.44504084014, 707, 0.173795476893, 1, 14, 10.482993197279, 11.0, 2.103944276106, 8.636942675159, 2.826518792996, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21, 6.743099787686, 393, 6.711252653928, 3149, 6.791932059448, 28, 6.700636942675), [(912, 1.28897338403, -912), (869, 1.271647389809, -869), (912.0, 1.28897338403, -912.0), (752, 1.226779252111, -752), (300, 1.079617834395, -300), (300, 1.079617834395, -300), (921.466076350301, 1.292851149458, -921.466076350301), (919.466076350301, 1.292029909363, -919.466076350301), (907, 1.286934514394, -907), (892, 1.280856423174, -892), (-37.6363548885, 0.990833003307, 37.6363548885), (604, 1.174364896074, -604), (875.481788252584, 1.274229222885, -875.481788252584), (822.074603928555, 1.253263554647, -822.074603928555), (1112.866962991302, 1.376587770856, -1112.866962991302), (-181, 0.957401741586, 181)], ((8.636942675159, 9.0, 2.826518792996, 1, 14), [(1, 1, 0.006802721088, 18, 0.03821656051), (4, 2, 0.013605442177, 36, 0.076433121019), (5, 4, 0.027210884354, 45, 0.095541401274), (8, 8, 0.054421768707, 64, 0.135881104034), (9, 16, 0.108843537415, 87, 0.184713375796), (10, 32, 0.21768707483, 105, 0.222929936306), (11, 64, 0.43537414966, 96, 0.203821656051), (14, 20, 0.136054421769, 20, 0.042462845011)], [('r', 1, 18, 0.03821656051, '1', 1, '1', 1, '0', 1, '11', 2, '1', 1, 18, 0.004424778761), ('rows', 2, 18, 0.03821656051, '010', 3, '0100', 4, '100', 3, '011', 3, '01', 2, 72, 0.017699115044), ('x', 3, 18, 0.03821656051, '011', 3, '0101', 4, '110', 3, '0011', 4, '001', 3, 72, 0.017699115044), ('_', 4, 15, 0.031847133758, '00100', 5, '01100', 5, '101000', 6, '1011', 4, '0001', 4, 75, 0.018436578171), ('p', 5, 12, 0.025477707006, '00101', 5, '01101', 5, '101010', 6, '00011', 5, '00001', 5, 60, 0.014749262537), ('axes', 6, 9, 0.019108280255, '00110', 5, '01110', 5, '101100', 6, '10011', 5, '000001', 6, 45, 0.011061946903), ('col', 7, 9, 0.019108280255, '00111', 5, '01111', 5, '101110', 6, '01011', 5, '0000001', 7, 45, 0.011061946903), ('path', 8, 9, 0.019108280255, '0001000', 7, '00100000', 8, '1110000', 7, '000011', 6, '00000001', 8, 72, 0.017699115044), ('t', 9, 9, 0.019108280255, '0001001', 7, '00100001', 8, '1110010', 7, '100011', 6, '000000001', 9, 72, 0.017699115044), ('ki', 10, 8, 0.016985138004, '0001010', 7, '00100010', 8, '1110100', 7, '010011', 6, '0000000001', 10, 64, 0.015732546706)], [('ArgumentParser', 96, 1, 0.002123142251, '0000001100000', 13, '00111100000', 11, '1011011000000', 13, '01010000011', 11, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 96, 11, 0.002704031465), ('DictReader', 97, 1, 0.002123142251, '0000001100001', 13, '00111100001', 11, '1011011000010', 13, '00001000011', 11, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 97, 11, 0.002704031465), ('FeedforwardParams', 98, 1, 0.002123142251, '0000001100010', 13, '00111100010', 11, '1011011000100', 13, '10001000011', 11, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 98, 11, 0.002704031465), ('TorqueController', 99, 1, 0.002123142251, '0000001100011', 13, '00111100011', 11, '1011011000110', 13, '01001000011', 11, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 99, 11, 0.002704031465), ('__file__', 100, 1, 0.002123142251, '0000001100100', 13, '00111100100', 11, '1011011001000', 13, '00101000011', 11, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 100, 11, 0.002704031465), ('__name__', 101, 1, 0.002123142251, '0000001100101', 13, '00111100101', 11, '1011011001010', 13, '10101000011', 11, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 101, 11, 0.002704031465), ('action', 102, 1, 0.002123142251, '0000001100110', 13, '00111100110', 11, '1011011001100', 13, '00000100011', 11, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 102, 11, 0.002704031465), ('alpha', 103, 1, 0.002123142251, '0000001100111', 13, '00111100111', 11, '1011011001110', 13, '10000100011', 11, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 103, 11, 0.002704031465), ('append', 104, 1, 0.002123142251, '0000001101000', 13, '00111101000', 11, '1011011010000', 13, '01000100011', 11, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 104, 11, 0.002704031465), ('argparse', 105, 1, 0.002123142251, '0000001101001', 13, '00111101001', 11, '1011011010010', 13, '00100100011', 11, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 105, 11, 0.002704031465)], [(1, 1, 1, 0.006802721088, 18, 0.03821656051, 18, 0.004424778761, 18.0), (2, 3, 2, 0.013605442177, 36, 0.076433121019, 144, 0.035398230088, 18.0), (4, 7, 4, 0.027210884354, 45, 0.095541401274, 225, 0.055309734513, 11.25), (8, 15, 8, 0.054421768707, 64, 0.135881104034, 512, 0.125860373648, 8.0), (16, 31, 16, 0.108843537415, 87, 0.184713375796, 783, 0.192477876106, 5.4375), (32, 63, 32, 0.21768707483, 105, 0.222929936306, 1050, 0.258112094395, 3.28125), (64, 127, 64, 0.43537414966, 96, 0.203821656051, 1056, 0.259587020649, 1.5), (128, -1, 20, 0.136054421769, 20, 0.042462845011, 280, 0.068829891839, 1.0)], [(1, 1), (4, 2), (5, 4), (8, 8), (9, 16), (10, 32), (11, 64), (14, 128)], [(217, 1.053343166175), (-304, 0.933754630638), (648, 1.178168820456), (-15060, 0.221504264668), (-217, 0.949358226371), (-521, 0.886467640009), (431, 1.118504261754), (-15277, 0.210286895839), (304, 1.070945157526), (521, 1.128072763029), (952, 1.261754193016), (-14756, 0.237218919617), (-648, 0.848774795799), (-431, 0.894051130777), (-952, 0.792547395947), (-15708, 0.188007237012), (15060, 4.514585764294), (15277, 4.75540806293), (14756, 4.215515362824), (15708, 5.318944184768)], True, True, True), [(1, 'insert', 1, 119, '00111110111', 11), (2, 'path', 9, 8, '00100000', 8), (3, 'sys', 1, 142, '00010000001110', 14), (4, 'dirname', 1, 108, '00111101100', 11), (5, 'path', 9, 8, '00100000', 8), (6, 'os', 5, 27, '001011011', 9), (7, '__file__', 1, 100, '00111100100', 11), (8, 'KP', 3, 44, '0011001100', 10), (9, 'KD', 3, 42, '0011001010', 10), (10, 'KI_PID', 3, 43, '0011001011', 10)], [(462, 'out_dir', 4, 36, '0011000100', 10), (463, 'args', 6, 18, '001010010', 9), (464, 'dpi', 1, 109, '00111101101', 11), (465, 'print', 1, 132, '00010000000100', 14), (466, 'dumps', 1, 111, '00111101111', 11), (467, 'json', 2, 80, '00111010000', 11), (468, 'out', 3, 55, '0011010111', 10), (469, 'indent', 2, 76, '00111001100', 11), (470, '__name__', 1, 101, '00111100101', 11), (471, 'main', 2, 83, '00111010011', 11)], (), (), [(1, 11, 11.0, 0.0, 0.0), (2, 19, 9.5, -1.5, 0.863636363636), (4, 44, 11.0, 1.5, 1.157894736842), (8, 82, 10.25, -0.75, 0.931818181818), (16, 161, 10.0625, -0.1875, 0.981707317073), (32, 311, 9.71875, -0.34375, 0.965838509317), (64, 593, 9.265625, -0.453125, 0.953376205788), (128, 1211, 9.4609375, 0.1953125, 1.02107925801), (256, 2200, 8.59375, -0.8671875, 0.908340214699), (471, 4068, 8.636942675159, 0.043192675159, 1.005026056746)], [(10.666666666667, 11.866242038217, 12.138004246285, 2.029723991507, 1.235004916421, 1), (11.923566878981, 13.267515923567, 13.023354564756, 3.286624203822, 1.380530973451, 1), (8.883227176221, 9.352441613588, 10.029723991507, 0.246284501062, 1.028515240905, 1), (10.252653927813, 11.420382165605, 11.849256900212, 1.615711252654, 1.187069813176, 1), (8.636942675159, 9.097664543524, 9.743099787686, 0.0, 1.0, 1), (7.645435244161, 7.938428874735, 8.660297239915, -0.991507430998, 0.885201573255, 1), (8.200477326969, 8.517899761337, 9.291169451074, -0.43646534819, 0.949465295232, 1), (7.645435244161, 7.938428874735, 8.660297239915, -0.991507430998, 0.885201573255, 1), (5.736730360934, 6.286624203822, 6.530785562633, -2.900212314225, 0.664208456244, 1), (7.83864118896, 8.418259023355, 8.972399150743, -0.7983014862, 0.907571288102, 1), (8.653927813163, 9.157112526539, 9.802547770701, 0.016985138004, 1.001966568338, 1)], 0.589523980963135, [], [(8.648305084746, 0.011362409587, 1.001315559222), (8.625531914894, -0.011410760266, 0.998678842654)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.644527604771, 4.707808557561, 19.408121055678, 4.651885855096, 2182.720471583268, 4.673960606069, 272.406841960059, 6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.020097826646, 1.003008413887, -1.936305732484, 0.77581120944, 0.321008124136), (0.111392943419, 1.016674244621, -1.845010615711, 0.786381514258, 1.779199335263), (21.319460883971, 4.191278505176, 19.363057324841, 3.241887905605, 340.520408822375), (0.030713537899, 1.004597463972, -1.925690021231, 0.777040314651, 0.490565241709), (3142.319460883971, 471.369143314255, 3140.363057324841, 364.596607669617, 50190.00777243923), (0.062560671657, 1.009364614228, -1.893842887473, 0.780727630285, 0.999236594428), (386.319460883971, 58.827587590506, 384.363057324841, 45.502212389381, 6170.402782330915), (2.03631089435, 1.304812360048, 0.07990733522, 1.009251807986, 32.5245287396), (14.319460883971, 3.143458878882, 12.363057324841, 2.431415929204, 228.714445494814), (0.67402563981, 1.100893899145, -1.282377919321, 0.851524090462, 10.765726566626), (-5.761218521549, 0.137611737393, -7.717622080679, 0.106440511308, -92.019798106057), (0.097631184921, 1.014614267385, -1.858772374209, 0.784788154314, 1.559392668698), (0.211022234441, 1.031587605547, -1.745381324689, 0.797916764029, 3.370506315031), (-4.72300196104, 0.293020835743, -6.67940552017, 0.226647000983, -75.437112007429), (-0.406371309217, 0.939170880949, -2.362774868347, 0.726433883237, -6.490676527949), (-5.850030641453, 0.124317582781, -7.806434200583, 0.096157692115, -93.438330194769), (2.340692306476, 1.350374762549, 0.384288747346, 1.044493608653, 37.386194025569), (-1.401805974009, 0.790165741168, -3.358209533139, 0.611180754644, -22.390038188911), (0.020097826646, 1.003008413887, -1.936305732484, 0.77581120944, 0.321008124136), (-6.660441289383, 0.003008413887, -8.616844848513, 0.002326960755, -106.382436363733), (0.359800586731, 1.053858016618, -1.596602972399, 0.815142576205, 5.746835886469), (1.319460883971, 1.197508144336, -0.636942675159, 0.926253687316, 21.074799315058), (0.0, 1.0, -1.95640355913, 0.773484248685, 0.0), (0.004246284501, 1.000635620034, -1.952157274629, 0.773975890769, 0.067822847029), (0.511115333778, 1.076508096862, -1.445288225352, 0.832662056504, 8.163677466366), (-0.68696923549, 0.897168593199, -2.64337279462, 0.693945775254, -10.972465307198), (0.293366919456, 1.043913659416, -1.663036639674, 0.807450772545, 4.685738719751), (-0.194147930854, 0.97093828395, -2.150551489984, 0.75100546908, -3.100985205304), (0.184701840492, 1.027647744783, -1.771701718638, 0.794869343786, 2.950109600651), (0.094970887194, 1.014216051361, -1.861432671936, 0.784480140491, 1.516901647258), (0.0, 1.0, -1.95640355913, 0.773484248685, 0.0), (0.167156380737, 1.025021390914, -1.789247178393, 0.792837900437, 2.669868596382), (-0.528159700629, 0.920940557123, -2.484563259759, 0.71233301491, -8.435914874227), (0.369726898004, 1.055343871442, -1.586676661126, 0.816291861507, 5.905381714205), (-0.201175666464, 0.969886312621, -2.157579225594, 0.750191785827, -3.213234169575), (0.047923549253, 1.007173605067, -1.908480009877, 0.77903291921, 0.765448370049), (-0.054750609422, 0.991804462414, -2.011154168552, 0.767145129452, -0.874492089886), (-0.187221477956, 0.971975094419, -2.143625037086, 0.751807425647, -2.990353956927), (0.234595678216, 1.035116279411, -1.721807880914, 0.800646137682, 3.747027970772), (0.223602416104, 1.033470714297, -1.732801143026, 0.799373318986, 3.57144050498), (0.202547144894, 1.030318981953, -1.753856414236, 0.796935503661, 3.235139807732), (0.309166334236, 1.0462786504, -1.647237224894, 0.80928005582, 4.938091403963), (0.258236513792, 1.038655041054, -1.698167045338, 0.803383314072, 4.124626027272), (0.325021341142, 1.048651962888, -1.631382217988, 0.811115775646, 5.191332021197), (-6.61793064872, 0.009371768688, -8.57433420785, 0.007248915463, -105.703444487869), (0.32299278514, 1.048348311346, -1.63341077399, 0.810880905961, 5.158931355778), (-6.660801648883, 0.002954472207, -8.617205208013, 0.002285237715, -106.388192126743), (-5.257581542286, 0.21300041045, -7.213985101416, 0.164752462447, -83.975567015498), (-0.488853417947, 0.926824256328, -2.445256977077, 0.716883963569, -7.808103902784), (-6.625404273702, 0.00825305284, -8.581807832832, 0.006383606376, -105.822815322258)], [(86.674731810364, 1.844986645807, -208.837752219216, 0.47539769547), (84.606549992182, 1.824824068076, -210.905934037398, 0.470202404214), (105.071742243639, 2.024337972477, -190.440741785941, 0.521611150496), (161.065836104842, 2.570220960155, -134.446647924738, 0.66226881592), (116.089876458517, 2.131753087342, -179.422607571063, 0.549288802354), (74.424731810364, 1.725562146938, -221.087752219216, 0.444625585724), (74.424731810364, 1.725562146938, -221.087752219216, 0.444625585724), (96.314328413336, 1.938962482021, -199.198155616244, 0.499612448497), (116.297198720966, 2.133774259366, -179.215285308614, 0.549809597734), (69.24632439307, 1.675078170549, -226.26615963651, 0.431617379899), (62.66816856454, 1.610948132728, -232.84431546504, 0.415092993525), (-78.854168893791, 0.231255542535, -374.366652923371, 0.059587613946), (-95.80186572915, 0.066033485264, -391.31434975873, 0.017014847663), (-102.263166278808, 0.003042662392, -397.775650308388, 0.000784002796)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.155358898722, 0.155358898722, 12.153846153846, 121.5, 12.153846153846), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.173058013766, 0.328416912488, 11.0, 79.5, 11.0), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.169616519174, 0.498033431662, 10.0, 52.0, 10.0), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.115044247788, 0.613077679449, 9.75, 34.5, 9.75), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.044247787611, 0.65732546706, 9.0, 26.5, 9.0), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.106194690265, 0.763520157325, 9.0, 20.5, 9.0), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.043018682399, 0.806538839725, 8.333333333333, 15.0, 8.333333333333), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.062930186824, 0.869469026549, 8.0, 11.5, 8.0), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.057522123894, 0.926991150442, 6.5, 7.5, 6.5), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.926991150442, 0.0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.073008849558, 1.0, 3.666666666667, 3.0, 3.666666666667)], [('DT', 6, 0.012738853503, 6.294620748892, (17, '001010001', 9, 54, 0.013274336283), 0.055580874201, 0.012002961166, 8.636170212766, -0.000772462393, 0.999910562982, 6.68109215425, 0.000553038221, -0.000772462393, 8.612903225806, -0.024039449353, 0.997216671424, 6.667022364246, -0.013516751783, -0.024039449353), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (41, '0011001001', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('KD', 3, 0.006369426752, 7.294620748892, (42, '0011001010', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('KI_PID', 3, 0.006369426752, 7.294620748892, (43, '0011001011', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('KP', 3, 0.006369426752, 7.294620748892, (44, '0011001100', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('Q_START', 4, 0.008492569002, 6.879583249613, (29, '001011101', 9, 36, 0.008849557522), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (25, '001011001', 9, 45, 0.011061946903), 0.04825286817, 0.010420442483, 8.636170212766, -0.000772462393, 0.999910562982, 6.680474081792, -6.5034237e-05, -0.000772462393, 8.613733905579, -0.02320876958, 0.99731284895, 6.666460508509, -0.01407860752, -0.02320876958), ('T_END', 3, 0.006369426752, 7.294620748892, (45, '0011001101', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('_', 15, 0.031847133758, 4.972692654004, (4, '01100', 5, 75, 0.018436578171), 0.109770952004, 0.023705573059, 8.644680851064, 0.007738175905, 1.000895939246, 6.684071421262, 0.003532305233, 0.007738175905, 8.662280701754, 0.025338026595, 1.00293368007, 6.690025040516, 0.009485924487, 0.025338026595), ('abs', 3, 0.006369426752, 7.294620748892, (46, '0011001110', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('ap', 4, 0.008492569002, 6.879583249613, (30, '001011110', 9, 36, 0.008849557522), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('args', 6, 0.012738853503, 6.294620748892, (18, '001010010', 9, 54, 0.013274336283), 0.055580874201, 0.012002961166, 8.636170212766, -0.000772462393, 0.999910562982, 6.68109215425, 0.000553038221, -0.000772462393, 8.612903225806, -0.024039449353, 0.997216671424, 6.667022364246, -0.013516751783, -0.024039449353), ('ax', 3, 0.006369426752, 7.294620748892, (47, '0011001111', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('axes', 9, 0.019108280255, 5.70965824817, (6, '01110', 5, 45, 0.011061946903), 0.075623570382, 0.016331279268, 8.63829787234, 0.001355197181, 1.000156907048, 6.682430857406, 0.001891741376, 0.001355197181, 8.614718614719, -0.022224060441, 0.997426860259, 6.671618171492, -0.008920944537, -0.022224060441), ('bench', 4, 0.008492569002, 6.879583249613, (31, '001011111', 9, 36, 0.008849557522), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('c', 3, 0.006369426752, 7.294620748892, (48, '0011010000', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('col', 9, 0.019108280255, 5.70965824817, (7, '01111', 5, 45, 0.011061946903), 0.075623570382, 0.016331279268, 8.63829787234, 0.001355197181, 1.000156907048, 6.682430857406, 0.001891741376, 0.001355197181, 8.614718614719, -0.022224060441, 0.997426860259, 6.671618171492, -0.008920944537, -0.022224060441), ('ctl', 5, 0.010615711253, 6.557655154725, (26, '001011010', 9, 45, 0.011061946903), 0.04825286817, 0.010420442483, 8.636170212766, -0.000772462393, 0.999910562982, 6.680474081792, -6.5034237e-05, -0.000772462393, 8.613733905579, -0.02320876958, 0.99731284895, 6.666460508509, -0.01407860752, -0.02320876958), ('default', 3, 0.006369426752, 7.294620748892, (49, '0011010001', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('e', 7, 0.014861995754, 6.072228327555, (14, '00100110', 8, 56, 0.013765978368), 0.062553366486, 0.013508704919, 8.636170212766, -0.000772462393, 0.999910562982, 6.681606143442, 0.001067027413, -0.000772462393, 8.612068965517, -0.024873709642, 0.997120079341, 6.668113963956, -0.012425152073, -0.024873709642), ('err', 3, 0.006369426752, 7.294620748892, (50, '0011010010', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('f', 6, 0.012738853503, 6.294620748892, (19, '001010011', 9, 54, 0.013274336283), 0.055580874201, 0.012002961166, 8.636170212766, -0.000772462393, 0.999910562982, 6.68109215425, 0.000553038221, -0.000772462393, 8.612903225806, -0.024039449353, 0.997216671424, 6.667022364246, -0.013516751783, -0.024039449353), ('fig', 4, 0.008492569002, 6.879583249613, (32, '0011000000', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('float', 7, 0.014861995754, 6.072228327555, (15, '00100111', 8, 56, 0.013765978368), 0.062553366486, 0.013508704919, 8.636170212766, -0.000772462393, 0.999910562982, 6.681606143442, 0.001067027413, -0.000772462393, 8.612068965517, -0.024873709642, 0.997120079341, 6.668113963956, -0.012425152073, -0.024873709642), ('gazebo', 3, 0.006369426752, 7.294620748892, (51, '0011010011', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('inertia', 4, 0.008492569002, 6.879583249613, (33, '0011000001', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('join', 3, 0.006369426752, 7.294620748892, (52, '0011010100', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('k', 4, 0.008492569002, 6.879583249613, (34, '0011000010', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('key', 3, 0.006369426752, 7.294620748892, (53, '0011010101', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('ki', 8, 0.016985138004, 5.879583249613, (10, '00100010', 8, 64, 0.015732546706), 0.069221512566, 0.014948723624, 8.63829787234, 0.001355197181, 1.000156907048, 6.682046156411, 0.001507040382, 0.001355197181, 8.613390928726, -0.023551746434, 0.997273138503, 6.669663659895, -0.010875456134, -0.023551746434), ('label', 4, 0.008492569002, 6.879583249613, (35, '0011000011', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('len', 8, 0.016985138004, 5.879583249613, (11, '00100011', 8, 64, 0.015732546706), 0.069221512566, 0.014948723624, 8.63829787234, 0.001355197181, 1.000156907048, 6.682046156411, 0.001507040382, 0.001355197181, 8.613390928726, -0.023551746434, 0.997273138503, 6.669663659895, -0.010875456134, -0.023551746434), ('math', 6, 0.012738853503, 6.294620748892, (20, '001010100', 9, 54, 0.013274336283), 0.055580874201, 0.012002961166, 8.636170212766, -0.000772462393, 0.999910562982, 6.68109215425, 0.000553038221, -0.000772462393, 8.612903225806, -0.024039449353, 0.997216671424, 6.667022364246, -0.013516751783, -0.024039449353), ('max', 8, 0.016985138004, 5.879583249613, (12, '00100100', 8, 64, 0.015732546706), 0.069221512566, 0.014948723624, 8.63829787234, 0.001355197181, 1.000156907048, 6.682046156411, 0.001507040382, 0.001355197181, 8.613390928726, -0.023551746434, 0.997273138503, 6.669663659895, -0.010875456134, -0.023551746434), ('name', 6, 0.012738853503, 6.294620748892, (21, '001010101', 9, 54, 0.013274336283), 0.055580874201, 0.012002961166, 8.636170212766, -0.000772462393, 0.999910562982, 6.68109215425, 0.000553038221, -0.000772462393, 8.612903225806, -0.024039449353, 0.997216671424, 6.667022364246, -0.013516751783, -0.024039449353), ('open', 3, 0.006369426752, 7.294620748892, (54, '0011010110', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('os', 5, 0.010615711253, 6.557655154725, (27, '001011011', 9, 45, 0.011061946903), 0.04825286817, 0.010420442483, 8.636170212766, -0.000772462393, 0.999910562982, 6.680474081792, -6.5034237e-05, -0.000772462393, 8.613733905579, -0.02320876958, 0.99731284895, 6.666460508509, -0.01407860752, -0.02320876958), ('out', 3, 0.006369426752, 7.294620748892, (55, '0011010111', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('out_dir', 4, 0.008492569002, 6.879583249613, (36, '0011000100', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('p', 12, 0.025477707006, 5.294620748892, (5, '01101', 5, 60, 0.014749262537), 0.093501947624, 0.020192202127, 8.644680851064, 0.007738175905, 1.000895939246, 6.683359532279, 0.00282041625, 0.007738175905, 8.63834422658, 0.00140155142, 1.000162274021, 6.679539369755, -0.000999746274, 0.00140155142), ('path', 9, 0.019108280255, 5.70965824817, (8, '00100000', 8, 72, 0.017699115044), 0.075623570382, 0.016331279268, 8.63829787234, 0.001355197181, 1.000156907048, 6.682430857406, 0.001891741376, 0.001355197181, 8.614718614719, -0.022224060441, 0.997426860259, 6.671618171492, -0.008920944537, -0.022224060441), ('payload', 6, 0.012738853503, 6.294620748892, (22, '001010110', 9, 54, 0.013274336283), 0.055580874201, 0.012002961166, 8.636170212766, -0.000772462393, 0.999910562982, 6.68109215425, 0.000553038221, -0.000772462393, 8.612903225806, -0.024039449353, 0.997216671424, 6.667022364246, -0.013516751783, -0.024039449353), ('payload_kg', 5, 0.010615711253, 6.557655154725, (28, '001011100', 9, 45, 0.011061946903), 0.04825286817, 0.010420442483, 8.636170212766, -0.000772462393, 0.999910562982, 6.680474081792, -6.5034237e-05, -0.000772462393, 8.613733905579, -0.02320876958, 0.99731284895, 6.666460508509, -0.01407860752, -0.02320876958), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (56, '0011011000', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('q', 6, 0.012738853503, 6.294620748892, (23, '001010111', 9, 54, 0.013274336283), 0.055580874201, 0.012002961166, 8.636170212766, -0.000772462393, 0.999910562982, 6.68109215425, 0.000553038221, -0.000772462393, 8.612903225806, -0.024039449353, 0.997216671424, 6.667022364246, -0.013516751783, -0.024039449353), ('qd', 6, 0.012738853503, 6.294620748892, (24, '001011000', 9, 54, 0.013274336283), 0.055580874201, 0.012002961166, 8.636170212766, -0.000772462393, 0.999910562982, 6.68109215425, 0.000553038221, -0.000772462393, 8.612903225806, -0.024039449353, 0.997216671424, 6.667022364246, -0.013516751783, -0.024039449353), ('qdes', 3, 0.006369426752, 7.294620748892, (57, '0011011001', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('qq', 4, 0.008492569002, 6.879583249613, (37, '0011000101', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('r', 18, 0.03821656051, 4.70965824817, (1, '1', 1, 18, 0.004424778761), 0.124757439597, 0.026941978229, 8.646808510638, 0.009865835479, 1.001142283311, 6.684648850409, 0.00410973438, 0.009865835479, 8.693156732892, 0.056214057733, 1.006508559782, 6.70263625353, 0.022097137501, 0.056214057733), ('rows', 18, 0.03821656051, 4.70965824817, (2, '0100', 4, 72, 0.017699115044), 0.124757439597, 0.026941978229, 8.646808510638, 0.009865835479, 1.001142283311, 6.684648850409, 0.00410973438, 0.009865835479, 8.693156732892, 0.056214057733, 1.006508559782, 6.70263625353, 0.022097137501, 0.056214057733), ('run_step', 3, 0.006369426752, 7.294620748892, (58, '0011011010', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('series', 3, 0.006369426752, 7.294620748892, (59, '0011011011', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('sqrt', 3, 0.006369426752, 7.294620748892, (60, '0011011100', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('ss', 3, 0.006369426752, 7.294620748892, (61, '0011011101', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('stats', 4, 0.008492569002, 6.879583249613, (38, '0011000110', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('sum', 7, 0.014861995754, 6.072228327555, (16, '001010000', 9, 63, 0.015486725664), 0.062553366486, 0.013508704919, 8.636170212766, -0.000772462393, 0.999910562982, 6.681606143442, 0.001067027413, -0.000772462393, 8.612068965517, -0.024873709642, 0.997120079341, 6.668113963956, -0.012425152073, -0.024873709642), ('t', 9, 0.019108280255, 5.70965824817, (9, '00100001', 8, 72, 0.017699115044), 0.075623570382, 0.016331279268, 8.63829787234, 0.001355197181, 1.000156907048, 6.682430857406, 0.001891741376, 0.001355197181, 8.614718614719, -0.022224060441, 0.997426860259, 6.671618171492, -0.008920944537, -0.022224060441), ('tau', 8, 0.016985138004, 5.879583249613, (13, '00100101', 8, 64, 0.015732546706), 0.069221512566, 0.014948723624, 8.63829787234, 0.001355197181, 1.000156907048, 6.682046156411, 0.001507040382, 0.001355197181, 8.613390928726, -0.023551746434, 0.997273138503, 6.669663659895, -0.010875456134, -0.023551746434), ('taus', 4, 0.008492569002, 6.879583249613, (39, '0011000111', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('tip', 3, 0.006369426752, 7.294620748892, (62, '0011011110', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('track', 4, 0.008492569002, 6.879583249613, (40, '0011001000', 10, 40, 0.009832841691), 0.040497356543, 0.00874560188, 8.634042553191, -0.002900121968, 0.999664218917, 6.679698490352, -0.000840625677, -0.002900121968, 8.614561027837, -0.022381647322, 0.99740861458, 6.66652973132, -0.014009384709, -0.022381647322), ('w', 3, 0.006369426752, 7.294620748892, (63, '0011011111', 10, 30, 0.007374631268), 0.032205387295, 0.006954910634, 8.634042553191, -0.002900121968, 0.999664218917, 6.678655458446, -0.001883657583, -0.002900121968, 8.617521367521, -0.019421307638, 0.997751367773, 6.667384165276, -0.013154950753, -0.019421307638), ('x', 18, 0.03821656051, 4.70965824817, (3, '0101', 4, 72, 0.017699115044), 0.124757439597, 0.026941978229, 8.646808510638, 0.009865835479, 1.001142283311, 6.684648850409, 0.00410973438, 0.009865835479, 8.693156732892, 0.056214057733, 1.006508559782, 6.70263625353, 0.022097137501, 0.056214057733)], (63, (-0.016869255903, -0.022224060441, -0.024873709642, 0.056214057733), (-0.00090755189, -0.002900121968, -0.002900121968, 0.009865835479)), ((0, 58, 0, 1, 4, 0), ([], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'abs', 'ap', 'args', 'ax', 'axes', 'bench', 'c', 'col', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'ki', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'path', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 't', 'tau', 'taus', 'tip', 'track', 'w'], [], ['p'], ['_', 'r', 'rows', 'x'], []), [('r', 18, 4.70965824817, 1, 0.056214057733, 0.009865835479), ('rows', 18, 4.70965824817, 2, 0.056214057733, 0.009865835479), ('x', 18, 4.70965824817, 3, 0.056214057733, 0.009865835479), ('_', 15, 4.972692654004, 4, 0.025338026595, 0.007738175905), ('p', 12, 5.294620748892, 5, 0.00140155142, 0.007738175905), ('axes', 9, 5.70965824817, 6, -0.022224060441, 0.001355197181), ('col', 9, 5.70965824817, 7, -0.022224060441, 0.001355197181), ('path', 9, 5.70965824817, 8, -0.022224060441, 0.001355197181), ('t', 9, 5.70965824817, 9, -0.022224060441, 0.001355197181), ('ki', 8, 5.879583249613, 10, -0.023551746434, 0.001355197181)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 41, -0.019421307638, -0.002900121968), ('KD', 3, 7.294620748892, 42, -0.019421307638, -0.002900121968), ('KI_PID', 3, 7.294620748892, 43, -0.019421307638, -0.002900121968), ('KP', 3, 7.294620748892, 44, -0.019421307638, -0.002900121968), ('T_END', 3, 7.294620748892, 45, -0.019421307638, -0.002900121968), ('abs', 3, 7.294620748892, 46, -0.019421307638, -0.002900121968), ('ax', 3, 7.294620748892, 47, -0.019421307638, -0.002900121968), ('c', 3, 7.294620748892, 48, -0.019421307638, -0.002900121968), ('default', 3, 7.294620748892, 49, -0.019421307638, -0.002900121968), ('err', 3, 7.294620748892, 50, -0.019421307638, -0.002900121968)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-elias inventory")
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
