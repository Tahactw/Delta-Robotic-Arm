import ast,collections,math,os,unittest
# Distinct case-sensitively; online adaptive Huffman NYT rebuild profile.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 6026, 8.392757660167, 1.647673857661, 1.244277744488, 0.803679085662, 1183.029829800603, 173, 545, 1202, 0.199468967806, 1384, 0.22967142383, 3440, 0.570859608364, 14.947976878613, 6.311926605505, 2, 17, 6.782729805014, 4, 9, 8.0, 1.085905498395, 1.0, 0.0, 0, 1.0, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605, 6.770194986072, 4849, 6.898328690808, 28, 6.782729805014, 8.532033426184, 8.994428969359, 9.545961002786), [(-100, 0.983676134509, 100), (-432, 0.933106224837, 432), (-828, 0.879194630872, 828), (1156, 1.237371663244, -1156), (1073, 1.216636381991, -1073), (1156.0, 1.237371663244, -1156.0), (830, 1.1597382602, -830), (282, 1.049094707521, -282), (282, 1.049094707521, -282), (1183.029829800603, 1.244277744488, -1183.029829800603), (1181.029829800603, 1.243764107582, -1181.029829800603), (1165, 1.23966262086, -1165), (1154, 1.236863711002, -1154), (-575.417244099215, 0.912834286514, 575.417244099215), (374, 1.066171266808, -374), (1107.755493535626, 1.225233920778, -1107.755493535626), (1169.230876850457, 1.240742528048, -1169.230876850457), (1549.442640524726, 1.346123709829, -1549.442640524726), (-238, 0.962005108557, 238)], ((8.392757660167, 7.0, 4.069254642116, 2, 17), [(2, 1, 0.00139275766), (3, 12, 0.016713091922), (4, 70, 0.097493036212), (5, 98, 0.136490250696), (6, 125, 0.174094707521), (7, 83, 0.115598885794), (8, 104, 0.144846796657), (9, 55, 0.076601671309), (10, 4, 0.005571030641), (11, 7, 0.009749303621), (12, 9, 0.012534818942), (13, 11, 0.015320334262), (14, 19, 0.026462395543), (15, 30, 0.041782729805), (16, 54, 0.075208913649), (17, 36, 0.050139275766)], [(4, 2, 0.011560693642), (5, 4, 0.023121387283), (6, 12, 0.06936416185), (7, 22, 0.127167630058), (8, 67, 0.387283236994), (9, 66, 0.381502890173)], [('checks', 100, 14, 193, 0.03202787919, 43, '0111', 4), ('Check', 10, 11, 151, 0.025058081646, 33, '0010', 4), ('root', 94, 14, 132, 0.021905077995, 23, '10010', 5), ('append', 111, 14, 123, 0.02041154995, 22, '10000', 5), ('str', 12, 11, 98, 0.016262860936, 21, '01101', 5), ('FAIL', 3, 9, 110, 0.018254231663, 19, '01000', 5), ('WARN', 2, 9, 88, 0.01460338533, 14, '110011', 6), ('PASS', 1, 8, 81, 0.013441752406, 13, '110001', 6), ('group', 11, 11, 92, 0.015267175573, 13, '110010', 6), ('Path', 61, 14, 71, 0.011782276801, 12, '100011', 6)], [('ImportError', 185, 15, 15, 0.002489213409, 1, '000110000', 9), ('Iterable', 651, 17, 17, 0.00282110853, 1, '000110001', 9), ('ModuleNotFoundError', 186, 15, 15, 0.002489213409, 1, '000110010', 9), ('ParseError', 424, 16, 16, 0.002655160969, 1, '000110011', 9), ('SystemExit', 717, 17, 17, 0.00282110853, 1, '000110100', 9), ('X_OK', 137, 15, 15, 0.002489213409, 1, '000110101', 9), ('__class__', 191, 15, 15, 0.002489213409, 1, '000110110', 9), ('__file__', 76, 14, 14, 0.002323265848, 1, '000110111', 9), ('access', 134, 14, 14, 0.002323265848, 1, '000111000', 9), ('allow_unbuilt_plugin', 674, 17, 17, 0.00282110853, 1, '000111001', 9)], True), [(1, 'PASS', False, 0, '00001100', 8, 8), (2, 'WARN', False, 0, '100010110', 9, 17), (3, 'FAIL', False, 0, '000000110', 9, 26), (4, 'REQUIRED_FILES', False, 0, '1100001111', 10, 36), (5, 'REQUIRED_MODULES', False, 0, '1000010000', 10, 46), (6, 'TOOLS', False, 0, '0100010011', 10, 56), (7, 'COLOUR_GROUPS', False, 0, '0000000001', 10, 66), (8, 'COLOUR_MIN_COUNT', False, 0, '11100000010', 11, 77), (9, 'dataclass', False, 0, '11000111011', 11, 88), (10, 'Check', False, 0, '10100000011', 11, 99)], [(709, 'print', True, 2, '00001110', 8, 5950), (710, 'render_text', True, 1, '001011000', 9, 5959), (711, 'root', True, 22, '10010', 5, 5964), (712, 'checks', True, 42, '0111', 4, 5968), (713, 'strict', True, 3, '10111110', 8, 5976), (714, 'args', True, 6, '1000011', 7, 5983), (715, 'failed', True, 4, '11101010', 8, 5991), (716, '__name__', True, 1, '000110111', 9, 6000), (717, 'SystemExit', False, 0, '10000100100010010', 17, 6017), (718, 'main', True, 1, '001101110', 9, 6026)], (), (), [(1, 8, 8.0, 0.0, 0.0), (2, 17, 8.5, 0.5, 1.0625), (4, 36, 9.0, 0.5, 1.058823529412), (8, 77, 9.625, 0.625, 1.069444444444), (16, 149, 9.3125, -0.3125, 0.967532467532), (32, 290, 9.0625, -0.25, 0.973154362416), (64, 506, 7.90625, -1.15625, 0.872413793103), (128, 1026, 8.015625, 0.109375, 1.013833992095), (256, 2050, 8.0078125, -0.0078125, 0.999025341131), (718, 6026, 8.392757660167, 0.384945160167, 1.048071200489)], [(8.626740947075, 0.233983286908, 1.027879190176, 1), (8.277158774373, -0.115598885794, 0.986226352473, 1), (8.091922005571, -0.300835654596, 0.964155326917, 1), (8.392757660167, 0.0, 1.0, 1), (8.392757660167, 0.0, 1.0, 1), (8.392757660167, 0.0, 1.0, 1), (6.25069637883, -2.142061281337, 0.744772651842, 1), (7.200557103064, -1.192200557103, 0.857948888151, 1), (8.385793871866, -0.006963788301, 0.999170262197, 1), (7.745125348189, -0.647632311978, 0.922834384335, 1), (7.870014771049, -0.522742889118, 0.937715002591, 1), (7.745125348189, -0.647632311978, 0.922834384335, 1), (5.678272980501, -2.714484679666, 0.676568204447, 1), (7.466573816156, -0.926183844011, 0.88964487222, 1), (8.199164345404, -0.193593314763, 0.976933289081, 1)], 0.6107434329284556, [], [(8.404728789986, 0.011971129819, 1.00142636429), (8.379358437936, -0.013399222231, 0.998403478002)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (5.913954913803, 6.234463080858, 6.616755954816, 4.701430040845, 4.781557082609, 19.408121055678, 4.692741566437, 3361.070678535174, 4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(1.786949623678, 1.264926230125, 0.139275766017, 1.016594756057, 30.749270296677), (2.249345166853, 1.33347920244, 0.601671309192, 1.071689346167, 38.706028200025), (2.800877200279, 1.415247205563, 1.153203342618, 1.137404580153, 48.196618952211), (0.037646002508, 1.005581250524, -1.610027855153, 0.80816461998, 0.647800638229), (0.153244888302, 1.022719493603, -1.494428969359, 0.821938267507, 2.636990114066), (21.254916197494, 4.151171552472, 19.607242339833, 3.336209757717, 365.74795093823), (0.025111183566, 1.003722886817, -1.622562674095, 0.806671091935, 0.432105393861), (4842.254916197494, 718.893959211947, 4840.607242339833, 577.760039827415, 83324.00829360238), (0.040431517828, 1.005994220237, -1.607242339833, 0.808496515101, 0.695732914755), (598.254916197494, 89.69495675876, 596.607242339833, 72.085960836376, 10294.583507403117), (2.449090632172, 1.363092691489, 0.801416774511, 1.095489087969, 42.143185701419), (24.254916197494, 4.595939933093, 22.607242339833, 3.693660803186, 417.371012756938), (1.126782492759, 1.167052408206, -0.520891364903, 0.937935612346, 19.38932075997), (-5.870431991921, 0.129672489801, -7.518105849582, 0.104215068038, -101.016557873823), (0.104838908447, 1.015543010512, -1.542834949214, 0.816170678139, 1.804035150589), (0.019218597424, 1.002849274818, -1.628455260237, 0.805968988243, 0.330707614289), (-4.94424814791, 0.266984919287, -6.591922005571, 0.214570195818, -85.079075928864), (-0.510324248919, 0.924341303405, -2.15799810658, 0.74287377356, -8.781500083184), (-5.945361966623, 0.118563661965, -7.593035824284, 0.09528713544, -102.305929445858), (1.979150180781, 1.293421140305, 0.33147632312, 1.039495519416, 34.056597376985), (-1.472593310173, 0.781679019373, -3.120267167834, 0.628219079571, -25.339925161621), (0.037646002508, 1.005581250524, -1.610027855153, 0.80816461998, 0.647800638229), (-6.707437799998, 0.005581250524, -8.355111657659, 0.004485534318, -115.419492064818), (0.491684999722, 1.072895313701, -1.155988857939, 0.862263524726, 8.460761711998), (1.254916197494, 1.186049014992, -0.392757660167, 0.953202787919, 21.594205480175), (0.0, 1.0, -1.647673857661, 0.803679085662, 0.0), (0.00278551532, 1.000412969713, -1.644888342341, 0.804010980783, 0.047932276526), (0.435776669888, 1.06460656126, -1.211897187773, 0.855602027743, 7.498708656262), (-0.424755749412, 0.937027357725, -2.072429607073, 0.753069290097, -7.30906410325), (0.117028987895, 1.017350264477, -1.530644869766, 0.817623130353, 2.013798225568), (-0.149010983907, 0.977908208664, -1.796684841568, 0.785924375001, -2.564134411302), (0.152263316386, 1.022573969552, -1.495410541275, 0.821821312872, 2.620099531505), (0.121880812774, 1.018069577242, -1.525793044887, 0.818201226978, 2.097286910775), (0.0, 1.0, -1.647673857661, 0.803679085662, 0.0), (0.118854667432, 1.017620932654, -1.528819190229, 0.817840660706, 2.045213948088), (-0.288570643003, 0.957217634139, -1.936244500664, 0.769295792984, -4.965633380939), (0.228275469108, 1.03384323691, -1.419398388553, 0.830878187358, 3.928092884478), (-0.15750412887, 0.976649047887, -1.805177986531, 0.784912413819, -2.71028179379), (0.092653593457, 1.013736462907, -1.555020264204, 0.814718793611, 1.594354060915), (-0.014538473218, 0.99784458227, -1.662212330879, 0.801946821512, -0.250173500568), (-0.146929002471, 0.978216875168, -1.794602860132, 0.786172443814, -2.528308325846), (0.212411400053, 1.031491291476, -1.435262457608, 0.828987978002, 3.655108945308), (0.172801912976, 1.025618942334, -1.474871944685, 0.824268493813, 2.973521278643), (0.158849406816, 1.023550397811, -1.488824450845, 0.822606047842, 2.733430915973), (0.19707867481, 1.029218121017, -1.450595182851, 0.827161078446, 3.391268204292), (0.170808028319, 1.025323336718, -1.476865829342, 0.824030921761, 2.939211135014), (0.290845648221, 1.043119649323, -1.35682820944, 0.838333446004, 5.004780959279), (-6.686970240576, 0.008615691611, -8.334644098237, 0.006924251156, -115.067292703047), (0.232103237456, 1.03441072702, -1.415570620205, 0.831334267291, 3.99395992518), (-6.722930859202, 0.003284309573, -8.370604716863, 0.002639530915, -115.686091782503), (-5.324541704921, 0.210604069449, -6.972215562582, 0.169258085972, -91.623048529806), (-0.719959631908, 0.893261573468, -2.367633489569, 0.717895644622, -12.388840194979), (-6.658682846018, 0.012809471167, -8.306356703679, 0.010294704075, -114.580532063726)], [(82.884477207213, 1.772681749895, -145.949484586927, 0.565759062507), (82.131415982723, 1.765661416482, -146.702545811417, 0.563518492675), (83.17769237595, 1.775415217214, -145.656269418189, 0.566631460447), (200.55717355848, 2.869672983902, -28.276788235659, 0.915868568721), (144.275553475717, 2.344993548647, -84.558408318422, 0.748414853228), (66.731415982723, 1.622096549461, -162.102545811417, 0.517699143218), (66.731415982723, 1.622096549461, -162.102545811417, 0.517699143218), (106.674312918656, 1.994459970698, -122.159648875483, 0.636540542766), (98.764746985081, 1.920723880994, -130.069214809058, 0.613007350197), (89.051457875514, 1.830172773243, -139.782503918626, 0.58410757175), (76.208520857169, 1.710445854724, -152.625440936971, 0.54589620686), (-81.114733810244, 0.243816495264, -309.948695604383, 0.077815091058), (-100.81228135932, 0.060188196918, -329.64624315346, 0.019209323876), (-107.027636942068, 0.002246203559, -335.861598736208, 0.0007168856)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.10769996681, 0.10769996681, 15.829268292683, 390.268292682927, 15.829268292683), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.186193162961, 0.293893129771, 11.448979591837, 256.142857142857, 11.448979591837), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.127447726518, 0.421340856289, 10.24, 326.52, 10.24), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.111018918022, 0.532359774311, 9.291666666667, 248.333333333333, 9.291666666667), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.061566544972, 0.593926319283, 9.275, 358.625, 9.275), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.042316627946, 0.636242947229, 8.5, 442.8, 8.5), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.052771324262, 0.68901427149, 7.571428571429, 340.666666666667, 7.571428571429), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.027713242615, 0.716727514106, 6.958333333333, 178.333333333333, 6.958333333333), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.008961168271, 0.725688682376, 6.0, 101.0, 6.0), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.059077331563, 0.78476601394, 7.12, 271.6, 7.12), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.21523398606, 1.0, 5.472573839662, 40.083333333333, 5.472573839662)], [('Check', 33, 0.045961002786, 4.443445914465, (10, 11, 151, 0.025058081646), 0.14155814241, 0.030277641617, 8.400278940028, 0.007521279861, 1.000896163116, 6.748264499571, 0.003180697065, 0.007521279861, 8.513868613139, 0.121110952972, 1.014430412253, 6.788085771794, 0.043001969288, 0.121110952972), ('FAIL', 19, 0.026462395543, 5.239912520379, (3, 9, 110, 0.018254231663), 0.096112230094, 0.020557289099, 8.404463040446, 0.011705380279, 1.001394700139, 6.747130562041, 0.002046759535, 0.011705380279, 8.434907010014, 0.042149349847, 1.005022109723, 6.747305510425, 0.002221707919, 0.042149349847), ('Optional', 3, 0.004178272981, 7.902877533102, (58, 13, 27, 0.004480584135), 0.022887983066, 0.004895473597, 8.398884239888, 0.006126579721, 1.000729984109, 6.74308999687, -0.001993805636, 0.006126579721, 8.387412587413, -0.005345072755, 0.999363132719, 6.734185324556, -0.01089847795, -0.005345072755), ('PASS', 13, 0.018105849582, 5.787400315682, (1, 8, 81, 0.013441752406), 0.072631981547, 0.015535136798, 8.403068340307, 0.01031068014, 1.001228521132, 6.746341431773, 0.001257629266, 0.01031068014, 8.414184397163, 0.021426736996, 1.00255300318, 6.736382627783, -0.008701174723, 0.021426736996), ('Path', 12, 0.016713091922, 5.902877533102, (61, 14, 71, 0.011782276801), 0.068382667174, 0.014626257835, 8.403068340307, 0.01031068014, 1.001228521132, 6.746173559913, 0.001089757407, 0.01031068014, 8.412181303116, 0.019423642949, 1.002314333826, 6.735083262681, -0.010000539825, 0.019423642949), ('WARN', 14, 0.019498607242, 5.680485111765, (2, 9, 88, 0.01460338533), 0.076774054808, 0.016421078134, 8.403068340307, 0.01031068014, 1.001228521132, 6.746496363775, 0.001412561269, 0.01031068014, 8.421875, 0.029117339833, 1.003469341188, 6.737846384011, -0.007237418495, 0.029117339833), ('action', 4, 0.005571030641, 7.487840033823, (633, 17, 42, 0.006969797544), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.379551820728, -0.013205839439, 0.998426519629, 6.732862933377, -0.012220869129, -0.013205839439), ('add_argument', 5, 0.006963788301, 7.165911938936, (627, 17, 50, 0.008297378029), 0.03458935694, 0.007398261487, 8.391910739191, -0.000846920976, 0.999899089071, 6.74428212096, -0.000801681546, -0.000846920976, 8.380084151473, -0.012673508694, 0.998489947022, 6.732050926176, -0.01303287633, -0.012673508694), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (96, 14, 37, 0.006140059741), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.380952380952, -0.011805279215, 0.998593396868, 6.732862933377, -0.012220869129, -0.011805279215), ('append', 22, 0.030640668524, 5.028408415186, (111, 14, 123, 0.02041154995), 0.106795816915, 0.022842384166, 8.39470013947, 0.001942479303, 1.000231447086, 6.747433012532, 0.002349210026, 0.001942479303, 8.439655172414, 0.046897512247, 1.005587854927, 6.754449992292, 0.009366189786, 0.046897512247), ('arg', 3, 0.004178272981, 7.902877533102, (57, 13, 24, 0.003982741454), 0.022887983066, 0.004895473597, 8.397489539749, 0.004731879582, 1.000563805101, 6.74308999687, -0.001993805636, 0.004731879582, 8.39020979021, -0.002547869957, 0.999696420407, 6.734185324556, -0.01089847795, -0.002547869957), ('args', 7, 0.009749303621, 6.680485111765, (654, 17, 64, 0.010620643877), 0.045144729721, 0.009655933062, 8.39470013947, 0.001942479303, 1.000231447086, 6.745024197634, -5.9604872e-05, 0.001942479303, 8.385372714487, -0.00738494568, 0.999120081149, 6.731585511038, -0.013498291468, -0.00738494568), ('argv', 3, 0.004178272981, 7.902877533102, (649, 17, 34, 0.005642217059), 0.022887983066, 0.004895473597, 8.393305439331, 0.000547779163, 1.000065268078, 6.74308999687, -0.001993805636, 0.000547779163, 8.38041958042, -0.012338079748, 0.998529913498, 6.734185324556, -0.01089847795, -0.012338079748), ('attrib', 3, 0.004178272981, 7.902877533102, (346, 16, 32, 0.005310321938), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.379020979021, -0.013736681146, 0.998363269654, 6.734185324556, -0.01089847795, -0.013736681146), ('b', 7, 0.009749303621, 6.680485111765, (30, 13, 37, 0.006140059741), 0.045144729721, 0.009655933062, 8.398884239888, 0.006126579721, 1.000729984109, 6.745024197634, -5.9604872e-05, 0.006126579721, 8.396624472574, 0.003866812407, 1.000460732046, 6.731585511038, -0.013498291468, 0.003866812407), ('base', 3, 0.004178272981, 7.902877533102, (66, 14, 25, 0.004148689014), 0.022887983066, 0.004895473597, 8.39470013947, 0.001942479303, 1.000231447086, 6.74308999687, -0.001993805636, 0.001942479303, 8.386013986014, -0.006743674153, 0.999196488875, 6.734185324556, -0.01089847795, -0.006743674153), ('bool', 4, 0.005571030641, 7.487840033823, (97, 14, 39, 0.006471954862), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.380952380952, -0.011805279215, 0.998593396868, 6.732862933377, -0.012220869129, -0.011805279215), ('c', 6, 0.008356545961, 6.902877533102, (595, 17, 57, 0.009459010953), 0.039983649859, 0.008552038056, 8.391910739191, -0.000846920976, 0.999899089071, 6.744687273059, -0.000396529447, -0.000846920976, 8.380617977528, -0.012139682639, 0.998553552583, 6.731647477201, -0.013436325305, -0.012139682639), ('cand', 4, 0.005571030641, 7.487840033823, (85, 14, 31, 0.005144374378), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.387955182073, -0.004802478094, 0.999427783061, 6.732862933377, -0.012220869129, -0.004802478094), ('candidates', 4, 0.005571030641, 7.487840033823, (62, 13, 29, 0.004812479257), 0.028914625114, 0.006184502296, 8.397489539749, 0.004731879582, 1.000563805101, 6.74377371374, -0.001310088766, 0.004731879582, 8.393557422969, 0.000799762802, 1.000095292017, 6.732862933377, -0.012220869129, 0.000799762802), ('check', 10, 0.013927576602, 6.165911938936, (559, 17, 81, 0.013441752406), 0.059524853427, 0.012731674411, 8.396094839609, 0.003337179442, 1.000397626094, 6.745788837085, 0.000705034578, 0.003337179442, 8.392655367232, -0.000102292935, 0.999987811761, 6.733029712319, -0.012054090187, -0.000102292935), ('checks', 43, 0.059888579387, 4.061575279121, (100, 14, 193, 0.03202787919), 0.168602488154, 0.03606211289, 8.397489539749, 0.004731879582, 1.000563805101, 6.748804313737, 0.003720511231, 0.004731879582, 8.573333333333, 0.180575673166, 1.021515654387, 6.826936892481, 0.081853089975, 0.180575673166), ('colour', 7, 0.009749303621, 6.680485111765, (361, 16, 60, 0.009956853634), 0.045144729721, 0.009655933062, 8.391910739191, -0.000846920976, 0.999899089071, 6.745024197634, -5.9604872e-05, -0.000846920976, 8.388185654008, -0.004572006159, 0.999455243873, 6.731585511038, -0.013498291468, -0.004572006159), ('counts', 10, 0.013927576602, 6.165911938936, (592, 17, 83, 0.013773647527), 0.059524853427, 0.012731674411, 8.39470013947, 0.001942479303, 1.000231447086, 6.745788837085, 0.000705034578, 0.001942479303, 8.391242937853, -0.001514722314, 0.999819520308, 6.733029712319, -0.012054090187, -0.001514722314), ('detail', 10, 0.013927576602, 6.165911938936, (17, 12, 68, 0.011284434119), 0.059524853427, 0.012731674411, 8.407252440725, 0.014494780558, 1.001727058155, 6.745788837085, 0.000705034578, 0.014494780558, 8.405367231638, 0.012609571471, 1.001502434835, 6.733029712319, -0.012054090187, 0.012609571471), ('diffuse', 4, 0.005571030641, 7.487840033823, (354, 16, 39, 0.006471954862), 0.028914625114, 0.006184502296, 8.391910739191, -0.000846920976, 0.999899089071, 6.74377371374, -0.001310088766, -0.000846920976, 8.382352941176, -0.010404718991, 0.998760274106, 6.732862933377, -0.012220869129, -0.010404718991), ('exc', 4, 0.005571030641, 7.487840033823, (192, 15, 36, 0.005974112181), 0.028914625114, 0.006184502296, 8.397489539749, 0.004731879582, 1.000563805101, 6.74377371374, -0.001310088766, 0.004731879582, 8.386554621849, -0.006203038318, 0.999260905823, 6.732862933377, -0.012220869129, -0.006203038318), ('expected', 5, 0.006963788301, 7.165911938936, (438, 16, 47, 0.007799535347), 0.03458935694, 0.007398261487, 8.391910739191, -0.000846920976, 0.999899089071, 6.74428212096, -0.000801681546, -0.000846920976, 8.380084151473, -0.012673508694, 0.998489947022, 6.732050926176, -0.01303287633, -0.012673508694), ('failed', 5, 0.006963788301, 7.165911938936, (604, 17, 50, 0.008297378029), 0.03458935694, 0.007398261487, 8.391910739191, -0.000846920976, 0.999899089071, 6.74428212096, -0.000801681546, -0.000846920976, 8.378681626928, -0.014076033239, 0.998322835734, 6.732050926176, -0.01303287633, -0.014076033239), ('found', 3, 0.004178272981, 7.902877533102, (334, 16, 32, 0.005310321938), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.379020979021, -0.013736681146, 0.998363269654, 6.734185324556, -0.01089847795, -0.013736681146), ('g', 6, 0.008356545961, 6.902877533102, (29, 12, 33, 0.005476269499), 0.039983649859, 0.008552038056, 8.393305439331, 0.000547779163, 1.000065268078, 6.744687273059, -0.000396529447, 0.000547779163, 8.391853932584, -0.000903727583, 0.999892320544, 6.731647477201, -0.013436325305, -0.000903727583), ('get', 4, 0.005571030641, 7.487840033823, (258, 15, 38, 0.006306007302), 0.028914625114, 0.006184502296, 8.391910739191, -0.000846920976, 0.999899089071, 6.74377371374, -0.001310088766, -0.000846920976, 8.382352941176, -0.010404718991, 0.998760274106, 6.732862933377, -0.012220869129, -0.010404718991), ('group', 13, 0.018105849582, 5.787400315682, (11, 11, 92, 0.015267175573), 0.072631981547, 0.015535136798, 8.404463040446, 0.011705380279, 1.001394700139, 6.746341431773, 0.001257629266, 0.011705380279, 8.412765957447, 0.02000829728, 1.002383995594, 6.736382627783, -0.008701174723, 0.02000829728), ('help', 5, 0.006963788301, 7.165911938936, (630, 17, 50, 0.008297378029), 0.03458935694, 0.007398261487, 8.393305439331, 0.000547779163, 1.000065268078, 6.74428212096, -0.000801681546, 0.000547779163, 8.381486676017, -0.01127098415, 0.998657058311, 6.732050926176, -0.01303287633, -0.01127098415), ('hint', 5, 0.006963788301, 7.165911938936, (19, 12, 42, 0.006969797544), 0.03458935694, 0.007398261487, 8.400278940028, 0.007521279861, 1.000896163116, 6.74428212096, -0.000801681546, 0.007521279861, 8.391304347826, -0.001453312341, 0.999826837328, 6.732050926176, -0.01303287633, -0.001453312341), ('is_file', 10, 0.013927576602, 6.165911938936, (87, 14, 63, 0.010454696316), 0.059524853427, 0.012731674411, 8.400278940028, 0.007521279861, 1.000896163116, 6.745788837085, 0.000705034578, 0.007521279861, 8.399717514124, 0.006959853957, 1.000829269024, 6.733029712319, -0.012054090187, 0.006959853957), ('join', 3, 0.004178272981, 7.902877533102, (412, 16, 33, 0.005476269499), 0.022887983066, 0.004895473597, 8.389121338912, -0.003636321255, 0.999566731055, 6.74308999687, -0.001993805636, -0.003636321255, 8.374825174825, -0.017932485342, 0.997863338122, 6.734185324556, -0.01089847795, -0.017932485342), ('len', 4, 0.005571030641, 7.487840033823, (26, 12, 37, 0.006140059741), 0.028914625114, 0.006184502296, 8.398884239888, 0.006126579721, 1.000729984109, 6.74377371374, -0.001310088766, 0.006126579721, 8.389355742297, -0.00340191787, 0.9995946603, 6.732862933377, -0.012220869129, -0.00340191787), ('line', 3, 0.004178272981, 7.902877533102, (570, 16, 33, 0.005476269499), 0.022887983066, 0.004895473597, 8.39470013947, 0.001942479303, 1.000231447086, 6.74308999687, -0.001993805636, 0.001942479303, 8.379020979021, -0.013736681146, 0.998363269654, 6.734185324556, -0.01089847795, -0.013736681146), ('lines', 6, 0.008356545961, 6.902877533102, (556, 16, 55, 0.009127115831), 0.039983649859, 0.008552038056, 8.393305439331, 0.000547779163, 1.000065268078, 6.744687273059, -0.000396529447, 0.000547779163, 8.38202247191, -0.010735188257, 0.998720898578, 6.731647477201, -0.013436325305, -0.010735188257), ('link', 7, 0.009749303621, 6.680485111765, (348, 16, 59, 0.009790906074), 0.045144729721, 0.009655933062, 8.393305439331, 0.000547779163, 1.000065268078, 6.745024197634, -5.9604872e-05, 0.000547779163, 8.388185654008, -0.004572006159, 0.999455243873, 6.731585511038, -0.013498291468, -0.004572006159), ('list', 12, 0.016713091922, 5.902877533102, (63, 13, 79, 0.013109857285), 0.068382667174, 0.014626257835, 8.404463040446, 0.011705380279, 1.001394700139, 6.746173559913, 0.001089757407, 0.011705380279, 8.412181303116, 0.019423642949, 1.002314333826, 6.735083262681, -0.010000539825, 0.019423642949), ('m', 3, 0.004178272981, 7.902877533102, (469, 16, 33, 0.005476269499), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.376223776224, -0.016533883943, 0.998029981966, 6.734185324556, -0.01089847795, -0.016533883943), ('matched', 6, 0.008356545961, 6.902877533102, (441, 16, 54, 0.008961168271), 0.039983649859, 0.008552038056, 8.390516039052, -0.002241621116, 0.999732910063, 6.744687273059, -0.000396529447, -0.002241621116, 8.38202247191, -0.010735188257, 0.998720898578, 6.731647477201, -0.013436325305, -0.010735188257), ('minimum', 3, 0.004178272981, 7.902877533102, (474, 16, 33, 0.005476269499), 0.022887983066, 0.004895473597, 8.393305439331, 0.000547779163, 1.000065268078, 6.74308999687, -0.001993805636, 0.000547779163, 8.377622377622, -0.015135282545, 0.99819662581, 6.734185324556, -0.01089847795, -0.015135282545), ('missing', 4, 0.005571030641, 7.487840033823, (400, 16, 40, 0.006637902423), 0.028914625114, 0.006184502296, 8.391910739191, -0.000846920976, 0.999899089071, 6.74377371374, -0.001310088766, -0.000846920976, 8.380952380952, -0.011805279215, 0.998593396868, 6.732862933377, -0.012220869129, -0.011805279215), ('model', 3, 0.004178272981, 7.902877533102, (341, 16, 31, 0.005144374378), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.38041958042, -0.012338079748, 0.998529913498, 6.734185324556, -0.01089847795, -0.012338079748), ('name', 12, 0.016713091922, 5.902877533102, (13, 11, 79, 0.013109857285), 0.068382667174, 0.014626257835, 8.401673640167, 0.00891598, 1.001062342124, 6.746173559913, 0.001089757407, 0.00891598, 8.412181303116, 0.019423642949, 1.002314333826, 6.735083262681, -0.010000539825, 0.019423642949), ('ok', 5, 0.006963788301, 7.165911938936, (243, 16, 43, 0.007135745105), 0.03458935694, 0.007398261487, 8.397489539749, 0.004731879582, 1.000563805101, 6.74428212096, -0.000801681546, 0.004731879582, 8.385694249649, -0.007063410518, 0.999158392175, 6.732050926176, -0.01303287633, -0.007063410518), ('os', 3, 0.004178272981, 7.902877533102, (135, 15, 29, 0.004812479257), 0.022887983066, 0.004895473597, 8.391910739191, -0.000846920976, 0.999899089071, 6.74308999687, -0.001993805636, -0.000846920976, 8.383216783217, -0.00954087695, 0.998863201186, 6.734185324556, -0.01089847795, -0.00954087695), ('p', 4, 0.005571030641, 7.487840033823, (453, 16, 40, 0.006637902423), 0.028914625114, 0.006184502296, 8.390516039052, -0.002241621116, 0.999732910063, 6.74377371374, -0.001310088766, -0.002241621116, 8.378151260504, -0.014606399663, 0.99825964239, 6.732862933377, -0.012220869129, -0.014606399663), ('parser', 7, 0.009749303621, 6.680485111765, (623, 17, 63, 0.010454696316), 0.045144729721, 0.009655933062, 8.39470013947, 0.001942479303, 1.000231447086, 6.745024197634, -5.9604872e-05, 0.001942479303, 8.385372714487, -0.00738494568, 0.999120081149, 6.731585511038, -0.013498291468, -0.00738494568), ('path', 10, 0.013927576602, 6.165911938936, (103, 14, 61, 0.010122801195), 0.059524853427, 0.012731674411, 8.397489539749, 0.004731879582, 1.000563805101, 6.745788837085, 0.000705034578, 0.004731879582, 8.396892655367, 0.0041349952, 1.000492686119, 6.733029712319, -0.012054090187, 0.0041349952), ('plugin', 4, 0.005571030641, 7.487840033823, (145, 15, 34, 0.005642217059), 0.028914625114, 0.006184502296, 8.391910739191, -0.000846920976, 0.999899089071, 6.74377371374, -0.001310088766, -0.000846920976, 8.383753501401, -0.009004158767, 0.998927151345, 6.732862933377, -0.012220869129, -0.009004158767), ('print', 3, 0.004178272981, 7.902877533102, (665, 17, 34, 0.005642217059), 0.022887983066, 0.004895473597, 8.393305439331, 0.000547779163, 1.000065268078, 6.74308999687, -0.001993805636, 0.000547779163, 8.38041958042, -0.012338079748, 0.998529913498, 6.734185324556, -0.01089847795, -0.012338079748), ('proc', 8, 0.011142061281, 6.487840033823, (238, 15, 61, 0.010122801195), 0.050106161865, 0.01071712574, 8.396094839609, 0.003337179442, 1.000397626094, 6.745312630125, 0.000228827618, 0.003337179442, 8.394366197183, 0.001608537016, 1.000191657746, 6.731817504412, -0.013266298094, 0.001608537016), ('r', 7, 0.009749303621, 6.680485111765, (28, 12, 35, 0.00580816462), 0.045144729721, 0.009655933062, 8.398884239888, 0.006126579721, 1.000729984109, 6.745024197634, -5.9604872e-05, 0.006126579721, 8.396624472574, 0.003866812407, 1.000460732046, 6.731585511038, -0.013498291468, 0.003866812407), ('readme', 3, 0.004178272981, 7.902877533102, (391, 16, 32, 0.005310321938), 0.022887983066, 0.004895473597, 8.389121338912, -0.003636321255, 0.999566731055, 6.74308999687, -0.001993805636, -0.003636321255, 8.379020979021, -0.013736681146, 0.998363269654, 6.734185324556, -0.01089847795, -0.013736681146), ('rel', 9, 0.012534818942, 6.317915032381, (101, 14, 54, 0.008961168271), 0.054893043072, 0.011740984002, 8.393305439331, 0.000547779163, 1.000065268078, 6.745564805114, 0.000481002608, 0.000547779163, 8.393511988717, 0.000754328549, 1.00008987851, 6.732308038576, -0.01277576393, 0.000754328549), ('returncode', 4, 0.005571030641, 7.487840033823, (244, 15, 37, 0.006140059741), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.385154061625, -0.007603598542, 0.999094028584, 6.732862933377, -0.012220869129, -0.007603598542), ('rgb', 8, 0.011142061281, 6.487840033823, (22, 12, 45, 0.007467640226), 0.050106161865, 0.01071712574, 8.393305439331, 0.000547779163, 1.000065268078, 6.745312630125, 0.000228827618, 0.000547779163, 8.398591549296, 0.005833889129, 1.000695109923, 6.731817504412, -0.013266298094, 0.005833889129), ('root', 23, 0.032033426184, 4.964278077766, (94, 14, 132, 0.021905077995), 0.110226229975, 0.023576109655, 8.398884239888, 0.006126579721, 1.000729984109, 6.74752450437, 0.002440701863, 0.006126579721, 8.447482014388, 0.054724354221, 1.006520425876, 6.757046075386, 0.01196227288, 0.054724354221), ('run', 4, 0.005571030641, 7.487840033823, (239, 16, 40, 0.006637902423), 0.028914625114, 0.006184502296, 8.39470013947, 0.001942479303, 1.000231447086, 6.74377371374, -0.001310088766, 0.001942479303, 8.379551820728, -0.013205839439, 0.998426519629, 6.732862933377, -0.012220869129, -0.013205839439), ('s', 6, 0.008356545961, 6.902877533102, (593, 16, 56, 0.009293063392), 0.039983649859, 0.008552038056, 8.39470013947, 0.001942479303, 1.000231447086, 6.744687273059, -0.000396529447, 0.001942479303, 8.380617977528, -0.012139682639, 0.998553552583, 6.731647477201, -0.013436325305, -0.012139682639), ('shutil', 3, 0.004178272981, 7.902877533102, (219, 15, 30, 0.004978426817), 0.022887983066, 0.004895473597, 8.391910739191, -0.000846920976, 0.999899089071, 6.74308999687, -0.001993805636, -0.000846920976, 8.381818181818, -0.010939478349, 0.998696557342, 6.734185324556, -0.01089847795, -0.010939478349), ('spec', 4, 0.005571030641, 7.487840033823, (180, 15, 35, 0.00580816462), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.383753501401, -0.009004158767, 0.998927151345, 6.732862933377, -0.012220869129, -0.009004158767), ('st_size', 3, 0.004178272981, 7.902877533102, (108, 14, 27, 0.004480584135), 0.022887983066, 0.004895473597, 8.391910739191, -0.000846920976, 0.999899089071, 6.74308999687, -0.001993805636, -0.000846920976, 8.381818181818, -0.010939478349, 0.998696557342, 6.734185324556, -0.01089847795, -0.010939478349), ('stat', 3, 0.004178272981, 7.902877533102, (109, 14, 27, 0.004480584135), 0.022887983066, 0.004895473597, 8.391910739191, -0.000846920976, 0.999899089071, 6.74308999687, -0.001993805636, -0.000846920976, 8.381818181818, -0.010939478349, 0.998696557342, 6.734185324556, -0.01089847795, -0.010939478349), ('status', 5, 0.006963788301, 7.165911938936, (15, 11, 44, 0.007301692665), 0.03458935694, 0.007398261487, 8.393305439331, 0.000547779163, 1.000065268078, 6.74428212096, -0.000801681546, 0.000547779163, 8.382889200561, -0.009868459606, 0.998824169599, 6.732050926176, -0.01303287633, -0.009868459606), ('str', 21, 0.029247910864, 5.095522611044, (12, 11, 98, 0.016262860936), 0.103302074872, 0.022095113344, 8.404463040446, 0.011705380279, 1.001394700139, 6.747337160717, 0.002253358211, 0.011705380279, 8.45050215208, 0.057744491913, 1.006880276335, 6.751958449588, 0.006874647082, 0.057744491913), ('strict', 4, 0.005571030641, 7.487840033823, (553, 17, 42, 0.006969797544), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.379551820728, -0.013205839439, 0.998426519629, 6.732862933377, -0.012220869129, -0.013205839439), ('subprocess', 4, 0.005571030641, 7.487840033823, (240, 15, 37, 0.006140059741), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.385154061625, -0.007603598542, 0.999094028584, 6.732862933377, -0.012220869129, -0.007603598542), ('tail', 3, 0.004178272981, 7.902877533102, (301, 16, 31, 0.005144374378), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.38041958042, -0.012338079748, 0.998529913498, 6.734185324556, -0.01089847795, -0.012338079748), ('text', 5, 0.006963788301, 7.165911938936, (293, 16, 45, 0.007467640226), 0.03458935694, 0.007398261487, 8.396094839609, 0.003337179442, 1.000397626094, 6.74428212096, -0.000801681546, 0.003337179442, 8.381486676017, -0.01127098415, 0.998657058311, 6.732050926176, -0.01303287633, -0.01127098415), ('tool', 4, 0.005571030641, 7.487840033823, (213, 15, 36, 0.005974112181), 0.028914625114, 0.006184502296, 8.393305439331, 0.000547779163, 1.000065268078, 6.74377371374, -0.001310088766, 0.000547779163, 8.385154061625, -0.007603598542, 0.999094028584, 6.732862933377, -0.012220869129, -0.007603598542), ('tuple', 3, 0.004178272981, 7.902877533102, (327, 16, 32, 0.005310321938), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.379020979021, -0.013736681146, 0.998363269654, 6.734185324556, -0.01089847795, -0.013736681146), ('validator', 3, 0.004178272981, 7.902877533102, (273, 16, 31, 0.005144374378), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.381818181818, -0.010939478349, 0.998696557342, 6.734185324556, -0.01089847795, -0.010939478349), ('visual', 3, 0.004178272981, 7.902877533102, (351, 16, 31, 0.005144374378), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.38041958042, -0.012338079748, 0.998529913498, 6.734185324556, -0.01089847795, -0.012338079748), ('visuals', 3, 0.004178272981, 7.902877533102, (421, 17, 33, 0.005476269499), 0.022887983066, 0.004895473597, 8.390516039052, -0.002241621116, 0.999732910063, 6.74308999687, -0.001993805636, -0.002241621116, 8.374825174825, -0.017932485342, 0.997863338122, 6.734185324556, -0.01089847795, -0.017932485342), ('w', 3, 0.004178272981, 7.902877533102, (401, 16, 32, 0.005310321938), 0.022887983066, 0.004895473597, 8.389121338912, -0.003636321255, 0.999566731055, 6.74308999687, -0.001993805636, -0.003636321255, 8.379020979021, -0.013736681146, 0.998363269654, 6.734185324556, -0.01089847795, -0.013736681146), ('which', 3, 0.004178272981, 7.902877533102, (218, 15, 29, 0.004812479257), 0.022887983066, 0.004895473597, 8.393305439331, 0.000547779163, 1.000065268078, 6.74308999687, -0.001993805636, 0.000547779163, 8.381818181818, -0.010939478349, 0.998696557342, 6.734185324556, -0.01089847795, -0.010939478349), ('world', 8, 0.011142061281, 6.487840033823, (275, 15, 61, 0.010122801195), 0.050106161865, 0.01071712574, 8.397489539749, 0.004731879582, 1.000563805101, 6.745312630125, 0.000228827618, 0.004731879582, 8.394366197183, 0.001608537016, 1.000191657746, 6.731817504412, -0.013266298094, 0.001608537016), ('wrong', 3, 0.004178272981, 7.902877533102, (468, 16, 33, 0.005476269499), 0.022887983066, 0.004895473597, 8.391910739191, -0.000846920976, 0.999899089071, 6.74308999687, -0.001993805636, -0.000846920976, 8.376223776224, -0.016533883943, 0.998029981966, 6.734185324556, -0.01089847795, -0.016533883943)], (83, (0.00058801222, -0.009004158767, -0.017932485342, 0.180575673166), (0.00212731908, 0.000547779163, -0.003636321255, 0.014494780558)), ((0, 39, 22, 9, 11, 2), ([], ['action', 'add_argument', 'allow_unbuilt', 'argv', 'attrib', 'bool', 'c', 'diffuse', 'expected', 'failed', 'found', 'get', 'help', 'join', 'line', 'lines', 'm', 'matched', 'minimum', 'missing', 'model', 'p', 'print', 'readme', 'run', 's', 'shutil', 'st_size', 'stat', 'strict', 'tail', 'text', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong'], ['Optional', 'arg', 'args', 'base', 'cand', 'check', 'colour', 'counts', 'exc', 'g', 'hint', 'len', 'link', 'ok', 'os', 'parser', 'plugin', 'returncode', 'spec', 'status', 'subprocess', 'tool'], ['b', 'candidates', 'is_file', 'path', 'proc', 'r', 'rel', 'rgb', 'world'], ['FAIL', 'PASS', 'Path', 'WARN', 'append', 'detail', 'group', 'list', 'name', 'root', 'str'], ['Check', 'checks']), [('checks', 43, 4.061575279121, 100, 0.180575673166, 0.004731879582), ('Check', 33, 4.443445914465, 10, 0.121110952972, 0.007521279861), ('root', 23, 4.964278077766, 94, 0.054724354221, 0.006126579721), ('append', 22, 5.028408415186, 111, 0.046897512247, 0.001942479303), ('str', 21, 5.095522611044, 12, 0.057744491913, 0.011705380279), ('FAIL', 19, 5.239912520379, 3, 0.042149349847, 0.011705380279), ('WARN', 14, 5.680485111765, 2, 0.029117339833, 0.01031068014), ('PASS', 13, 5.787400315682, 1, 0.021426736996, 0.01031068014), ('group', 13, 5.787400315682, 11, 0.02000829728, 0.011705380279), ('Path', 12, 5.902877533102, 61, 0.019423642949, 0.01031068014)], [('Optional', 3, 7.902877533102, 58, -0.005345072755, 0.006126579721), ('arg', 3, 7.902877533102, 57, -0.002547869957, 0.004731879582), ('argv', 3, 7.902877533102, 649, -0.012338079748, 0.000547779163), ('attrib', 3, 7.902877533102, 346, -0.013736681146, -0.002241621116), ('base', 3, 7.902877533102, 66, -0.006743674153, 0.001942479303), ('found', 3, 7.902877533102, 334, -0.013736681146, -0.002241621116), ('join', 3, 7.902877533102, 412, -0.017932485342, -0.003636321255), ('line', 3, 7.902877533102, 570, -0.013736681146, 0.001942479303), ('m', 3, 7.902877533102, 469, -0.016533883943, -0.002241621116), ('minimum', 3, 7.902877533102, 474, -0.015135282545, 0.000547779163)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-adaptive-huffman inventory")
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
