import ast,collections,math,os,unittest
# Distinct case-sensitively; tANS/FSE state-table profile.
# End-state variants use L+L//2 and 2L-1 at primary L=4096; 2R charge = 24.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 4096, 12, 6.68120540572, 0.00066628969, 1.000099735916, 0.99990027403, 6.711219252534, 0.022847623076, 0.002904677985, 0.00066628969, 0.000680458057, 0.000168281254, 0.00110718551, 0.14990234375, 0, 5703, 4096, 3149, 3161, 6.711252653928, 0.030713537899, 1.004597463972, 0.995423575973, 6.685774946921, 4096, 1, 1.0, 0, 0.0, 457, 2, 443, 8.820135266598, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21, 6.743099787686, 393), [(-607, 0.838906581741, 607), (-607, 0.838906581741, 607), (5.0, 1.001584283904, -5.0), (14.466076350301, 1.004597463972, -14.466076350301), (12.466076350301, 1.00395932731, -12.466076350301), (-1088, 0.74393975053, 1088), (205.866962991302, 1.069664194611, -205.866962991302), (-84.925396071445, 0.973836306844, 84.925396071445), (-31.518211747416, 0.990127476288, 31.518211747416), (-303, 0.91252886836, 303), (-944.6363548885, 0.769917188656, 944.6363548885), (-15, 0.995277078086, 15)], ((6.685774946921, 7.0, 1.26314295784, 4, 9), [5.0, 6.0, 6.0, 6.0, 7.0, 7.0, 7.0, 8.0, 8.0], [(4, 9), (5, 82), (6, 131), (7, 117), (8, 90), (9, 42)], [('r', 18, 152, 0.037109375, 0.03821656051, (4, 5, 4.684210526316)), ('rows', 18, 152, 0.037109375, 0.03821656051, (4, 5, 4.684210526316)), ('x', 18, 152, 0.037109375, 0.03821656051, (4, 5, 4.684210526316)), ('_', 15, 127, 0.031005859375, 0.031847133758, (5, 6, 5.007874015748)), ('p', 12, 102, 0.02490234375, 0.025477707006, (5, 6, 5.254901960784)), ('axes', 9, 77, 0.018798828125, 0.019108280255, (5, 6, 5.662337662338)), ('col', 9, 77, 0.018798828125, 0.019108280255, (5, 6, 5.662337662338)), ('path', 9, 77, 0.018798828125, 0.019108280255, (5, 6, 5.662337662338)), ('t', 9, 77, 0.018798828125, 0.019108280255, (5, 6, 5.662337662338)), ('ki', 8, 68, 0.0166015625, 0.016985138004, (5, 6, 5.882352941176))], [('ArgumentParser', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('DictReader', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('FeedforwardParams', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('TorqueController', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('__file__', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('__name__', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('action', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('alpha', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('append', 1, 10, 0.00244140625, 0.002123142251, (8, 9, 8.6)), ('argparse', 1, 9, 0.002197265625, 0.002123142251, (8, 9, 8.777777777778))], 'x', 'append', True, 4096, 3149, [(0, 0, 'ArgumentParser'), (1, 2481, 'path'), (2, 866, 'cap'), (3, 3347, 'settling'), (4, 1732, 'ki'), (5, 117, 'INTEGRAL_CLAMP'), (6, 2598, 'payload_kg'), (7, 983, 'ctl'), (8, 3464, 'step'), (9, 1849, 'legend')], [(4086, 3862, 'upper_arm_inertia'), (4087, 2247, 'os'), (4088, 632, 'args'), (4089, 3113, 'rows'), (4090, 1498, 'indent'), (4091, 3979, 'x'), (4092, 2364, 'p'), (4093, 749, 'axes'), (4094, 3230, 'run_step'), (4095, 1615, 'items')], True, [(4, 144, 0.03515625), (5, 650, 0.15869140625), (6, 1103, 0.269287109375), (7, 1136, 0.27734375), (8, 708, 0.1728515625), (9, 355, 0.086669921875)], (6.654052734375, 7.0, 1.272914264113, 4, 9), 6.624040797969, 5.799341021417, [('r', (26.907284768212, 5, 38)), ('rows', (26.87417218543, 5, 38)), ('x', (26.87417218543, 5, 38)), ('_', (32.206349206349, 5, 38)), ('p', (40.178217821782, 33, 71)), ('axes', (53.460526315789, 33, 71)), ('col', (52.960526315789, 33, 71)), ('path', (53.460526315789, 33, 71)), ('t', (53.460526315789, 33, 71)), ('ki', (60.641791044776, 33, 104))], [4162, 4271, 4338, 4404, 4479, 4603, 4775, 4923, 4926, 5064]), ([(471, 'main', 18, 14, 3481, 7, 0, 4096, 7577), (470, '__name__', 10, 4, 3137, 9, 409, 7577, 7233), (469, 'indent', 18, 10, 2865, 8, 65, 7233, 6961), (468, 'out', 26, 1, 308, 8, 49, 6961, 4404), (467, 'json', 18, 16, 3887, 7, 52, 4404, 7983), (466, 'dumps', 9, 6, 3512, 9, 303, 7983, 7608), (465, 'print', 9, 5, 1236, 9, 440, 7608, 5332), (464, 'dpi', 9, 1, 1691, 9, 212, 5332, 5787), (463, 'args', 51, 39, 3109, 6, 27, 5787, 7205), (462, 'out_dir', 35, 21, 2479, 7, 37, 7205, 6575)], [(10, 'KI_PID', 26, 14, 2493, 7, 97, 5217, 6589), (9, 'KD', 26, 25, 4068, 7, 61, 6589, 8164), (8, 'KP', 26, 5, 989, 8, 228, 8164, 5085), (7, '__file__', 10, 9, 2016, 8, 221, 5085, 6112), (6, 'os', 43, 4, 412, 7, 96, 6112, 4508), (5, 'path', 77, 63, 3293, 5, 28, 4508, 7389), (4, 'dirname', 9, 5, 3441, 9, 221, 7389, 7537), (3, 'sys', 9, 5, 1588, 9, 369, 7537, 5684), (2, 'path', 77, 11, 668, 6, 52, 5684, 4764), (1, 'insert', 9, 0, 1607, 9, 156, 4764, 5703)]), (), (), (), [(1, 8.830074998558, 8.830074998558, 9, 0.0, 0.0), (2, 14.563288457863, 7.281644228931, 15, -1.548430769626, 0.824641266368), (4, 32.223438454978, 8.055859613745, 33, 0.774215384813, 1.106324253214), (8, 60.508019346553, 7.563502418319, 61, -0.492357195425, 0.938882103334), (16, 117.838877075626, 7.364929817227, 118, -0.198572601092, 0.973745945977), (32, 231.894490924869, 7.246702841402, 232, -0.118226975824, 0.983947304488), (64, 451.20827866162, 7.050129354088, 452, -0.196573487314, 0.972874079203), (128, 896.158818628504, 7.001240770535, 897, -0.048888583553, 0.993065576375), (256, 1681.311676505296, 6.567623736349, 1682, -0.433617034186, 0.938065687441), (471, 3146.847746093919, 6.68120540572, 3149, 0.113581669371, 1.017294180351)], [(6.827442248171, 6.853503184713, 3220, 300, 256, 0.142250530786, 1.021195824106), (6.696707236903, 6.71974522293, 3155, 1181, 1024, 0.008492569002, 1.001265422335), (6.680613809365, 6.709129511677, 3146, 23370, 16384, -0.002123142251, 0.999683644416), (6.680543884083, 6.713375796178, 3146, 91309, 65536, 0.002123142251, 1.000316355584), (6.68069741714, 6.707006369427, 3147, 8153, 4096, -0.004246284501, 0.999367288833), (6.68120540572, 6.796178343949, 3189, 5650, 4096, 0.084925690021, 1.012654223347), (6.68120540572, 6.709129511677, 3148, 4707, 4096, -0.002123142251, 0.999683644416), (6.68120540572, 6.707006369427, 3147, 4478, 4096, -0.004246284501, 0.999367288833), (6.68120540572, 6.707006369427, 3147, 5766, 4096, -0.004246284501, 0.999367288833), (6.68120540572, 6.704883227176, 3146, 7586, 4096, -0.006369426752, 0.999050933249), (6.68120540572, 6.711252653928, 3149, 5756, 4096, 0.0, 1.0), (6.68120540572, 6.711252653928, 3149, 5703, 4096, 0.0, 1.0), (6.68120540572, 6.713375796178, 3150, 5703, 4096, 0.002123142251, 1.000316355584), (6.68120540572, 6.685774946921, 3149, 5703, 4096, -0.025477707006, 0.996203732996), (6.68120540572, 6.736730360934, 3149, 5703, 4096, 0.025477707006, 1.003796267004), (6.68120540572, 6.711252653928, 3149, 5756, 4096, 0.0, 1.0), (6.051483897517, 6.076433121019, 2850, 6239, 4096, -0.634819532909, 0.905409680481), (6.239045405566, 6.267303102625, 2614, 4868, 4096, -0.443949551303, 0.933849971951), (6.051483897517, 6.076433121019, 2850, 6239, 4096, -0.634819532909, 0.905409680481), (4.665668899994, 4.687898089172, 2196, 4637, 4096, -2.023354564756, 0.698513128757), (6.241839325592, 6.269639065817, 2941, 5799, 4096, -0.44161358811, 0.934198038595), (6.696289971588, 6.730360934183, 3158, 4417, 4096, 0.019108280255, 1.002847200253)], 0.589523980963135, [], [(6.718220338983, 0.006967685055, 1.00103820932, 6.68880669818, 3159), (6.704255319149, -0.006997334779, 0.998957372768, 6.673448889246, 3139)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.673960606069, 272.406841960059, 6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.062560671657, 1.009364614228, 0.031847133758, 1.004745333755, 0.999236594428), (386.319460883971, 58.827587590506, 386.288747346072, 58.558367605188, 6170.402782330915), (2.03631089435, 1.304812360048, 2.005597356451, 1.298840985412, 32.5245287396), (14.319460883971, 3.143458878882, 14.288747346072, 3.12907307814, 228.714445494814), (0.67402563981, 1.100893899145, 0.643312101911, 1.095855741854, 10.765726566626), (-5.761218521549, 0.137611737393, -5.791932059448, 0.136981967732, -92.019798106057), (0.097631184921, 1.014614267385, 0.066917647022, 1.009970962274, 1.559392668698), (0.211022234441, 1.031587605547, 0.180308696542, 1.026866623243, 3.370506315031), (-4.72300196104, 0.293020835743, -4.753715498938, 0.291679848149, -75.437112007429), (-0.406371309217, 0.939170880949, -0.437084847115, 0.934872836763, -6.490676527949), (-5.850030641453, 0.124317582781, -5.880744179352, 0.123748652808, -93.438330194769), (2.340692306476, 1.350374762549, 2.309978768577, 1.34419487504, 37.386194025569), (-1.401805974009, 0.790165741168, -1.432519511907, 0.786549607685, -22.390038188911), (0.020097826646, 1.003008413887, -0.010615711253, 0.998418222082, 0.321008124136), (-6.660441289383, 0.003008413887, -6.691154827282, 0.002994646109, -106.382436363733), (0.359800586731, 1.053858016618, 0.329087048832, 1.04903511547, 5.746835886469), (1.319460883971, 1.197508144336, 1.288747346072, 1.192027839291, 21.074799315058), (0.0, 1.0, -0.030713537899, 0.995423575973, 0.0), (0.004246284501, 1.000635620034, -0.026467253398, 0.99605628714, 0.067822847029), (0.511115333778, 1.076508096862, 0.480401795879, 1.071581539342, 8.163677466366), (-0.68696923549, 0.897168593199, -0.717682773389, 0.893062769293, -10.972465307198), (0.293366919456, 1.043913659416, 0.262653381558, 1.039136267863, 4.685738719751), (-0.194147930854, 0.97093828395, -0.224861468752, 0.966494858658, -3.100985205304), (0.184701840492, 1.027647744783, 0.153988302593, 1.022944792952, 2.950109600651), (0.094970887194, 1.014216051361, 0.064257349295, 1.009574568655, 1.516901647258), (0.0, 1.0, -0.030713537899, 0.995423575973, 0.0), (0.167156380737, 1.025021390914, 0.136442842839, 1.020330458392, 2.669868596382), (-0.528159700629, 0.920940557123, -0.558873238527, 0.91672594263, -8.435914874227), (0.369726898004, 1.055343871442, 0.339013360105, 1.050514170392, 5.905381714205), (-0.201175666464, 0.969886312621, -0.231889204362, 0.965447701596, -3.213234169575), (0.047923549253, 1.007173605067, 0.017210011355, 1.002564351581, 0.765448370049), (-0.054750609422, 0.991804462414, -0.085464147321, 0.987265544642, -0.874492089886), (-0.187221477956, 0.971975094419, -0.217935015855, 0.967526924243, -2.990353956927), (0.234595678216, 1.035116279411, 0.203882140317, 1.030379148399, 3.747027970772), (0.223602416104, 1.033470714297, 0.192888878205, 1.028741114089, 3.57144050498), (0.202547144894, 1.030318981953, 0.171833606995, 1.025603805408, 3.235139807732), (0.309166334236, 1.0462786504, 0.278452796338, 1.041490435645, 4.938091403963), (0.258236513792, 1.038655041054, 0.227522975894, 1.033901715168, 4.124626027272), (0.325021341142, 1.048651962888, 0.294307803243, 1.043852886848, 5.191332021197), (-6.61793064872, 0.009371768688, -6.648644186618, 0.009328879501, -105.703444487869), (0.32299278514, 1.048348311346, 0.292279247241, 1.043550624945, 5.158931355778), (-6.660801648883, 0.002954472207, -6.691515186782, 0.002940951289, -106.388192126743), (-5.257581542286, 0.21300041045, -5.288295080185, 0.212025630254, -83.975567015498), (-0.488853417947, 0.926824256328, -0.519566955845, 0.922582715532, -7.808103902784), (-6.625404273702, 0.00825305284, -6.656117811601, 0.008215283371, -105.822815322258)], [(86.674731810364, 1.844986645807, 84.467596202351, 1.80612386375), (84.606549992182, 1.824824068076, 82.39941438417, 1.786385990374), (105.071742243639, 2.024337972477, 102.864606635626, 1.981697335693), (161.065836104842, 2.570220960155, 158.85870049683, 2.516081849044), (116.089876458517, 2.131753087342, 113.882740850505, 2.086849859547), (74.424731810364, 1.725562146938, 72.217596202351, 1.689214921446), (74.424731810364, 1.725562146938, 72.217596202351, 1.689214921446), (96.314328413336, 1.938962482021, 94.107192805324, 1.898120193798), (116.297198720966, 2.133774259366, 114.090063112954, 2.088828457622), (69.24632439307, 1.675078170549, 67.039188785058, 1.639794339081), (62.66816856454, 1.610948132728, 60.461032956528, 1.577015135798), (-78.854168893791, 0.231255542535, -81.061304501803, 0.226384377874), (-95.80186572915, 0.066033485264, -98.009001337163, 0.064642556527), (-102.263166278808, 0.003042662392, -104.470301886821, 0.002978571778)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.145477604581, 0.145477604581, 8.803766770846, 9.173076923077, 8.807692307692), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.15924659861, 0.304724203191, 7.830074998558, 18.0, 7.84375), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.160055299807, 0.464779502998, 7.299560281859, 26.0, 7.376811594203), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.104801516246, 0.569581019244, 6.870716983055, 35.0, 6.875), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.041779811263, 0.611360830507, 6.573735245298, 43.0, 6.35), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.096516771097, 0.707877601604, 6.327574658029, 51.0, 6.270833333333), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.040661419877, 0.748539021481, 6.093109404391, 60.0, 6.095238095238), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.060124036606, 0.808663058087, 5.91253715875, 68.0, 5.875), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.065588074539, 0.874251132626, 5.733213459305, 77.0, 5.666666666667), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.874251132626, 0.0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.125748867374, 1.0, 4.88533999838, 137.0, 4.962962962963)], [('DT', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387, 36, 6.0), 0.055580874201, 0.012002961166, 6.710638297872, -0.000614356055, 0.99990845881, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 3142, -0.000614356055, 6.698924731183, -0.012327922745, 0.998163096611, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 3103, -0.012327922745), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 21, 7.0), 0.032205387295, 0.006954910634, 6.710638297872, -0.000614356055, 0.99990845881, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3142, -0.000614356055, 6.700854700855, -0.010397953073, 0.998450668808, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3124, -0.010397953073), ('KD', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.712765957447, 0.001513303519, 1.00022548749, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3143, 0.001513303519, 6.700854700855, -0.010397953073, 0.998450668808, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3124, -0.010397953073), ('KI_PID', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 23, 7.666666666667), 0.032205387295, 0.006954910634, 6.712765957447, 0.001513303519, 1.00022548749, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3143, 0.001513303519, 6.698717948718, -0.01253470521, 0.998132285304, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3123, -0.01253470521), ('KP', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.710638297872, -0.000614356055, 0.99990845881, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3142, -0.000614356055, 6.700854700855, -0.010397953073, 0.998450668808, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3124, -0.010397953073), ('Q_START', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 28, 7.0), 0.040497356543, 0.00874560188, 6.712765957447, 0.001513303519, 1.00022548749, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3143, 0.001513303519, 6.693790149893, -0.017462504035, 0.997398026131, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3114, -0.017462504035), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (43, 6.573735245298, 32.86867622649, 0.010444952816, 31, 6.2), 0.04825286817, 0.010420442483, 6.712765957447, 0.001513303519, 1.00022548749, 6.680474081792, -6.5034237e-05, 6.681100527114, -0.000104878606, 3143, 0.001513303519, 6.697424892704, -0.013827761224, 0.997939615458, 6.666460508509, -0.01407860752, 6.667612269469, -0.01359313625, 3109, -0.013827761224), ('T_END', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 24, 8.0), 0.032205387295, 0.006954910634, 6.712765957447, 0.001513303519, 1.00022548749, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3143, 0.001513303519, 6.698717948718, -0.01253470521, 0.998132285304, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3123, -0.01253470521), ('_', 15, 0.031847133758, 4.972692654004, (127, 5.011315313228, 75.169729698418, 0.023887310656, 75, 5.0), 0.109770952004, 0.023705573059, 6.71914893617, 0.007896282242, 1.001176573532, 6.684071421262, 0.003532305233, 6.684693356709, 0.003487950989, 3146, 0.007896282242, 6.728070175439, 0.016817521511, 1.002505869229, 6.690025040516, 0.009485924487, 6.691257711293, 0.010052305573, 3056, 0.016817521511), ('abs', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 21, 7.0), 0.032205387295, 0.006954910634, 6.717021276596, 0.005768622668, 1.000859544852, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3145, 0.005768622668, 6.702991452991, -0.008261200936, 0.998769052312, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3125, -0.008261200936), ('ap', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 28, 7.0), 0.040497356543, 0.00874560188, 6.714893617021, 0.003640963093, 1.000542516171, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3144, 0.003640963093, 6.693790149893, -0.017462504035, 0.997398026131, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3114, -0.017462504035), ('args', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387, 39, 6.5), 0.055580874201, 0.012002961166, 6.717021276596, 0.005768622668, 1.000859544852, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 3145, 0.005768622668, 6.698924731183, -0.012327922745, 0.998163096611, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 3103, -0.012327922745), ('ax', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 21, 7.0), 0.032205387295, 0.006954910634, 6.717021276596, 0.005768622668, 1.000859544852, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3145, 0.005768622668, 6.696581196581, -0.014671457347, 0.9978139018, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3122, -0.014671457347), ('axes', 9, 0.019108280255, 5.70965824817, (77, 5.733213459305, 51.598921133746, 0.016397018635, 52, 5.777777777778), 0.075623570382, 0.016331279268, 6.71914893617, 0.007896282242, 1.001176573532, 6.682430857406, 0.001891741376, 6.68309027464, 0.00188486892, 3146, 0.007896282242, 6.705627705628, -0.0056249483, 0.999161863129, 6.671618171492, -0.008920944537, 6.672557406842, -0.008647998877, 3086, -0.0056249483), ('bench', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 27, 6.75), 0.040497356543, 0.00874560188, 6.717021276596, 0.005768622668, 1.000859544852, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3145, 0.005768622668, 6.693790149893, -0.017462504035, 0.997398026131, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3114, -0.017462504035), ('c', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.714893617021, 0.003640963093, 1.000542516171, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3144, 0.003640963093, 6.700854700855, -0.010397953073, 0.998450668808, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3124, -0.010397953073), ('col', 9, 0.019108280255, 5.70965824817, (77, 5.733213459305, 51.598921133746, 0.016397018635, 50, 5.555555555556), 0.075623570382, 0.016331279268, 6.723404255319, 0.012151601391, 1.001810630894, 6.682430857406, 0.001891741376, 6.68309027464, 0.00188486892, 3148, 0.012151601391, 6.703463203463, -0.007789450465, 0.998839344774, 6.671618171492, -0.008920944537, 6.672557406842, -0.008647998877, 3085, -0.007789450465), ('ctl', 5, 0.010615711253, 6.557655154725, (43, 6.573735245298, 32.86867622649, 0.010444952816, 31, 6.2), 0.04825286817, 0.010420442483, 6.717021276596, 0.005768622668, 1.000859544852, 6.680474081792, -6.5034237e-05, 6.681100527114, -0.000104878606, 3145, 0.005768622668, 6.699570815451, -0.011681838477, 0.998259365415, 6.666460508509, -0.01407860752, 6.667612269469, -0.01359313625, 3110, -0.011681838477), ('default', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 23, 7.666666666667), 0.032205387295, 0.006954910634, 6.717021276596, 0.005768622668, 1.000859544852, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3145, 0.005768622668, 6.698717948718, -0.01253470521, 0.998132285304, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3123, -0.01253470521), ('e', 7, 0.014861995754, 6.072228327555, (60, 6.093109404391, 42.65176583074, 0.013553806626, 43, 6.142857142857), 0.062553366486, 0.013508704919, 6.714893617021, 0.003640963093, 1.000542516171, 6.681606143442, 0.001067027413, 6.682231174251, 0.001025768532, 3144, 0.003640963093, 6.700431034483, -0.010821619445, 0.998387541044, 6.668113963956, -0.012425152073, 6.668783660664, -0.012421745056, 3097, -0.010821619445), ('err', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.712765957447, 0.001513303519, 1.00022548749, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3143, 0.001513303519, 6.696581196581, -0.014671457347, 0.9978139018, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3122, -0.014671457347), ('f', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387, 37, 6.166666666667), 0.055580874201, 0.012002961166, 6.714893617021, 0.003640963093, 1.000542516171, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 3144, 0.003640963093, 6.694623655914, -0.016628998014, 0.997522221428, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 3101, -0.016628998014), ('fig', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 27, 6.75), 0.040497356543, 0.00874560188, 6.714893617021, 0.003640963093, 1.000542516171, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3144, 0.003640963093, 6.698072805139, -0.013179848789, 0.998036156666, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3116, -0.013179848789), ('float', 7, 0.014861995754, 6.072228327555, (60, 6.093109404391, 42.65176583074, 0.013553806626, 42, 6.0), 0.062553366486, 0.013508704919, 6.712765957447, 0.001513303519, 1.00022548749, 6.681606143442, 0.001067027413, 6.682231174251, 0.001025768532, 3143, 0.001513303519, 6.702586206897, -0.008666447031, 0.998708669234, 6.668113963956, -0.012425152073, 6.668783660664, -0.012421745056, 3098, -0.008666447031), ('gazebo', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.710638297872, -0.000614356055, 0.99990845881, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3142, -0.000614356055, 6.694444444444, -0.016808209483, 0.997495518296, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3121, -0.016808209483), ('inertia', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 28, 7.0), 0.040497356543, 0.00874560188, 6.712765957447, 0.001513303519, 1.00022548749, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3143, 0.001513303519, 6.698072805139, -0.013179848789, 0.998036156666, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3116, -0.013179848789), ('join', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 23, 7.666666666667), 0.032205387295, 0.006954910634, 6.708510638298, -0.00274201563, 0.999591430129, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3141, -0.00274201563, 6.690170940171, -0.021081713757, 0.996858751288, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3119, -0.021081713757), ('k', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 28, 7.0), 0.040497356543, 0.00874560188, 6.712765957447, 0.001513303519, 1.00022548749, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3143, 0.001513303519, 6.698072805139, -0.013179848789, 0.998036156666, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3116, -0.013179848789), ('key', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.710638297872, -0.000614356055, 0.99990845881, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3142, -0.000614356055, 6.692307692308, -0.01894496162, 0.997177134792, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3120, -0.01894496162), ('ki', 8, 0.016985138004, 5.879583249613, (68, 5.91253715875, 47.300297269997, 0.015031009152, 46, 5.75), 0.069221512566, 0.014948723624, 6.712765957447, 0.001513303519, 1.00022548749, 6.682046156411, 0.001507040382, 6.682669201273, 0.001463795554, 3143, 0.001513303519, 6.701943844492, -0.009308809435, 0.998612955, 6.669663659895, -0.010875456134, 6.670419854611, -0.010785551109, 3091, -0.009308809435), ('label', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 28, 7.0), 0.040497356543, 0.00874560188, 6.712765957447, 0.001513303519, 1.00022548749, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3143, 0.001513303519, 6.695931477516, -0.015321176412, 0.997717091398, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3115, -0.015321176412), ('len', 8, 0.016985138004, 5.879583249613, (68, 5.91253715875, 47.300297269997, 0.015031009152, 46, 5.75), 0.069221512566, 0.014948723624, 6.714893617021, 0.003640963093, 1.000542516171, 6.682046156411, 0.001507040382, 6.682669201273, 0.001463795554, 3144, 0.003640963093, 6.701943844492, -0.009308809435, 0.998612955, 6.669663659895, -0.010875456134, 6.670419854611, -0.010785551109, 3091, -0.009308809435), ('math', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387, 36, 6.0), 0.055580874201, 0.012002961166, 6.714893617021, 0.003640963093, 1.000542516171, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 3144, 0.003640963093, 6.698924731183, -0.012327922745, 0.998163096611, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 3103, -0.012327922745), ('max', 8, 0.016985138004, 5.879583249613, (68, 5.91253715875, 47.300297269997, 0.015031009152, 48, 6.0), 0.069221512566, 0.014948723624, 6.717021276596, 0.005768622668, 1.000859544852, 6.682046156411, 0.001507040382, 6.682669201273, 0.001463795554, 3145, 0.005768622668, 6.701943844492, -0.009308809435, 0.998612955, 6.669663659895, -0.010875456134, 6.670419854611, -0.010785551109, 3091, -0.009308809435), ('name', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387, 39, 6.5), 0.055580874201, 0.012002961166, 6.717021276596, 0.005768622668, 1.000859544852, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 3145, 0.005768622668, 6.698924731183, -0.012327922745, 0.998163096611, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 3103, -0.012327922745), ('open', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 21, 7.0), 0.032205387295, 0.006954910634, 6.708510638298, -0.00274201563, 0.999591430129, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3141, -0.00274201563, 6.696581196581, -0.014671457347, 0.9978139018, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3122, -0.014671457347), ('os', 5, 0.010615711253, 6.557655154725, (43, 6.573735245298, 32.86867622649, 0.010444952816, 33, 6.6), 0.04825286817, 0.010420442483, 6.710638297872, -0.000614356055, 0.99990845881, 6.680474081792, -6.5034237e-05, 6.681100527114, -0.000104878606, 3142, -0.000614356055, 6.695278969957, -0.015973683971, 0.997619865501, 6.666460508509, -0.01407860752, 6.667612269469, -0.01359313625, 3108, -0.015973683971), ('out', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 24, 8.0), 0.032205387295, 0.006954910634, 6.714893617021, 0.003640963093, 1.000542516171, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3144, 0.003640963093, 6.694444444444, -0.016808209483, 0.997495518296, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3121, -0.016808209483), ('out_dir', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 27, 6.75), 0.040497356543, 0.00874560188, 6.712765957447, 0.001513303519, 1.00022548749, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3143, 0.001513303519, 6.69164882227, -0.019603831658, 0.997078960863, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3113, -0.019603831658), ('p', 12, 0.025477707006, 5.294620748892, (102, 5.327574658029, 63.930895896342, 0.020315852896, 66, 5.5), 0.093501947624, 0.020192202127, 6.717021276596, 0.005768622668, 1.000859544852, 6.683359532279, 0.00282041625, 6.683982303772, 0.002776898053, 3145, 0.005768622668, 6.712418300654, 0.001165646726, 1.000173685418, 6.679539369755, -0.000999746274, 6.680581019833, -0.000624385887, 3069, 0.001165646726), ('path', 9, 0.019108280255, 5.70965824817, (77, 5.733213459305, 51.598921133746, 0.016397018635, 50, 5.555555555556), 0.075623570382, 0.016331279268, 6.712765957447, 0.001513303519, 1.00022548749, 6.682430857406, 0.001891741376, 6.68309027464, 0.00188486892, 3143, 0.001513303519, 6.705627705628, -0.0056249483, 0.999161863129, 6.671618171492, -0.008920944537, 6.672557406842, -0.008647998877, 3086, -0.0056249483), ('payload', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387, 37, 6.166666666667), 0.055580874201, 0.012002961166, 6.712765957447, 0.001513303519, 1.00022548749, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 3143, 0.001513303519, 6.698924731183, -0.012327922745, 0.998163096611, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 3103, -0.012327922745), ('payload_kg', 5, 0.010615711253, 6.557655154725, (43, 6.573735245298, 32.86867622649, 0.010444952816, 32, 6.4), 0.04825286817, 0.010420442483, 6.712765957447, 0.001513303519, 1.00022548749, 6.680474081792, -6.5034237e-05, 6.681100527114, -0.000104878606, 3143, 0.001513303519, 6.697424892704, -0.013827761224, 0.997939615458, 6.666460508509, -0.01407860752, 6.667612269469, -0.01359313625, 3109, -0.013827761224), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.710638297872, -0.000614356055, 0.99990845881, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3142, -0.000614356055, 6.696581196581, -0.014671457347, 0.9978139018, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3122, -0.014671457347), ('q', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387, 38, 6.333333333333), 0.055580874201, 0.012002961166, 6.717021276596, 0.005768622668, 1.000859544852, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 3145, 0.005768622668, 6.701075268817, -0.010177385111, 0.998483534202, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 3104, -0.010177385111), ('qd', 6, 0.012738853503, 6.294620748892, (51, 6.327574658029, 37.965447948171, 0.012064596387, 39, 6.5), 0.055580874201, 0.012002961166, 6.714893617021, 0.003640963093, 1.000542516171, 6.68109215425, 0.000553038221, 6.681749718042, 0.000544312322, 3144, 0.003640963093, 6.696774193548, -0.014478460379, 0.99784265902, 6.667022364246, -0.013516751783, 6.668409901649, -0.01279550407, 3102, -0.014478460379), ('qdes', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 23, 7.666666666667), 0.032205387295, 0.006954910634, 6.717021276596, 0.005768622668, 1.000859544852, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3145, 0.005768622668, 6.698717948718, -0.01253470521, 0.998132285304, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3123, -0.01253470521), ('qq', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 27, 6.75), 0.040497356543, 0.00874560188, 6.714893617021, 0.003640963093, 1.000542516171, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3144, 0.003640963093, 6.695931477516, -0.015321176412, 0.997717091398, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3115, -0.015321176412), ('r', 18, 0.03821656051, 4.70965824817, (152, 4.752072486556, 85.537304758015, 0.027181901274, 86, 4.777777777778), 0.124757439597, 0.026941978229, 6.71914893617, 0.007896282242, 1.001176573532, 6.684648850409, 0.00410973438, 6.685270268628, 0.004064862909, 3146, 0.007896282242, 6.730684326711, 0.019431672783, 1.002895386865, 6.70263625353, 0.022097137501, 6.703687588724, 0.022482183005, 3037, 0.019431672783), ('rows', 18, 0.03821656051, 4.70965824817, (152, 4.752072486556, 85.537304758015, 0.027181901274, 86, 4.777777777778), 0.124757439597, 0.026941978229, 6.71914893617, 0.007896282242, 1.001176573532, 6.684648850409, 0.00410973438, 6.685270268628, 0.004064862909, 3146, 0.007896282242, 6.726269315673, 0.015016661745, 1.002237534857, 6.70263625353, 0.022097137501, 6.703687588724, 0.022482183005, 3035, 0.015016661745), ('run_step', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 21, 7.0), 0.032205387295, 0.006954910634, 6.714893617021, 0.003640963093, 1.000542516171, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3144, 0.003640963093, 6.696581196581, -0.014671457347, 0.9978139018, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3122, -0.014671457347), ('series', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 21, 7.0), 0.032205387295, 0.006954910634, 6.712765957447, 0.001513303519, 1.00022548749, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3143, 0.001513303519, 6.694444444444, -0.016808209483, 0.997495518296, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3121, -0.016808209483), ('sqrt', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 21, 7.0), 0.032205387295, 0.006954910634, 6.708510638298, -0.00274201563, 0.999591430129, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3141, -0.00274201563, 6.694444444444, -0.016808209483, 0.997495518296, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3121, -0.016808209483), ('ss', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.706382978723, -0.004869675204, 0.999274401449, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3140, -0.004869675204, 6.696581196581, -0.014671457347, 0.9978139018, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3122, -0.014671457347), ('stats', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 26, 6.5), 0.040497356543, 0.00874560188, 6.708510638298, -0.00274201563, 0.999591430129, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3141, -0.00274201563, 6.695931477516, -0.015321176412, 0.997717091398, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3115, -0.015321176412), ('sum', 7, 0.014861995754, 6.072228327555, (60, 6.093109404391, 42.65176583074, 0.013553806626, 43, 6.142857142857), 0.062553366486, 0.013508704919, 6.710638297872, -0.000614356055, 0.99990845881, 6.681606143442, 0.001067027413, 6.682231174251, 0.001025768532, 3142, -0.000614356055, 6.700431034483, -0.010821619445, 0.998387541044, 6.668113963956, -0.012425152073, 6.668783660664, -0.012421745056, 3097, -0.010821619445), ('t', 9, 0.019108280255, 5.70965824817, (77, 5.733213459305, 51.598921133746, 0.016397018635, 52, 5.777777777778), 0.075623570382, 0.016331279268, 6.714893617021, 0.003640963093, 1.000542516171, 6.682430857406, 0.001891741376, 6.68309027464, 0.00188486892, 3144, 0.003640963093, 6.701298701299, -0.009953952629, 0.998516826419, 6.671618171492, -0.008920944537, 6.672557406842, -0.008647998877, 3084, -0.009953952629), ('tau', 8, 0.016985138004, 5.879583249613, (68, 5.91253715875, 47.300297269997, 0.015031009152, 48, 6.0), 0.069221512566, 0.014948723624, 6.712765957447, 0.001513303519, 1.00022548749, 6.682046156411, 0.001507040382, 6.682669201273, 0.001463795554, 3143, 0.001513303519, 6.699784017279, -0.011468636649, 0.998291133229, 6.669663659895, -0.010875456134, 6.670419854611, -0.010785551109, 3090, -0.011468636649), ('taus', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 28, 7.0), 0.040497356543, 0.00874560188, 6.710638297872, -0.000614356055, 0.99990845881, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3142, -0.000614356055, 6.695931477516, -0.015321176412, 0.997717091398, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3115, -0.015321176412), ('tip', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 24, 8.0), 0.032205387295, 0.006954910634, 6.708510638298, -0.00274201563, 0.999591430129, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3141, -0.00274201563, 6.696581196581, -0.014671457347, 0.9978139018, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3122, -0.014671457347), ('track', 4, 0.008492569002, 6.879583249613, (35, 6.870716983055, 27.48286793222, 0.008733459687, 28, 7.0), 0.040497356543, 0.00874560188, 6.710638297872, -0.000614356055, 0.99990845881, 6.679698490352, -0.000840625677, 6.68035503374, -0.00085037198, 3142, -0.000614356055, 6.695931477516, -0.015321176412, 0.997717091398, 6.66652973132, -0.014009384709, 6.667581736673, -0.013623669047, 3115, -0.015321176412), ('w', 3, 0.006369426752, 7.294620748892, (26, 7.299560281859, 21.898680845577, 0.006958926079, 22, 7.333333333333), 0.032205387295, 0.006954910634, 6.710638297872, -0.000614356055, 0.99990845881, 6.678655458446, -0.001883657583, 6.679286223807, -0.001919181913, 3142, -0.000614356055, 6.694444444444, -0.016808209483, 0.997495518296, 6.667384165276, -0.013154950753, 6.668226036502, -0.012979369217, 3121, -0.016808209483), ('x', 18, 0.03821656051, 4.70965824817, (152, 4.752072486556, 85.537304758015, 0.027181901274, 89, 4.944444444444), 0.124757439597, 0.026941978229, 6.717021276596, 0.005768622668, 1.000859544852, 6.684648850409, 0.00410973438, 6.685270268628, 0.004064862909, 3145, 0.005768622668, 6.730684326711, 0.019431672783, 1.002895386865, 6.70263625353, 0.022097137501, 6.703687588724, 0.022482183005, 3037, 0.019431672783)], (63, (-0.011110585835, -0.01253470521, -0.021081713757, 0.019431672783), (0.002492702371, 0.001513303519, -0.004869675204, 0.012151601391)), ((0, 49, 9, 1, 4, 0), ([], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'ap', 'args', 'ax', 'bench', 'c', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'gazebo', 'inertia', 'join', 'k', 'key', 'label', 'math', 'name', 'open', 'os', 'out', 'out_dir', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 'tau', 'taus', 'tip', 'track', 'w'], ['abs', 'axes', 'col', 'float', 'ki', 'len', 'max', 'path', 't'], ['p'], ['_', 'r', 'rows', 'x'], []), [('r', 18, 4.70965824817, 152, 0.019431672783, 0.007896282242), ('rows', 18, 4.70965824817, 152, 0.015016661745, 0.007896282242), ('x', 18, 4.70965824817, 152, 0.019431672783, 0.005768622668), ('_', 15, 4.972692654004, 127, 0.016817521511, 0.007896282242), ('p', 12, 5.294620748892, 102, 0.001165646726, 0.005768622668), ('axes', 9, 5.70965824817, 77, -0.0056249483, 0.007896282242), ('col', 9, 5.70965824817, 77, -0.007789450465, 0.012151601391), ('path', 9, 5.70965824817, 77, -0.0056249483, 0.001513303519), ('t', 9, 5.70965824817, 77, -0.009953952629, 0.003640963093), ('ki', 8, 5.879583249613, 68, -0.009308809435, 0.001513303519)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 26, -0.010397953073, -0.000614356055), ('KD', 3, 7.294620748892, 26, -0.010397953073, 0.001513303519), ('KI_PID', 3, 7.294620748892, 26, -0.01253470521, 0.001513303519), ('KP', 3, 7.294620748892, 26, -0.010397953073, -0.000614356055), ('T_END', 3, 7.294620748892, 26, -0.01253470521, 0.001513303519), ('abs', 3, 7.294620748892, 26, -0.008261200936, 0.005768622668), ('ax', 3, 7.294620748892, 26, -0.014671457347, 0.005768622668), ('c', 3, 7.294620748892, 26, -0.010397953073, 0.003640963093), ('default', 3, 7.294620748892, 26, -0.01253470521, 0.005768622668), ('err', 3, 7.294620748892, 26, -0.014671457347, 0.001513303519)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-tans inventory")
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
