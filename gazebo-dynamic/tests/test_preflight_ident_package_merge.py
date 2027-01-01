import ast,collections,math,os,unittest
# Distinct case-sensitively; length-limited Huffman package-merge profile.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 1, 10, 4870, 6.782729805014, 0.037646002508, 1.005581250524, 0.99444972694, 1.0, 0.0, 4, 9, 8.0, 8.0, 1.085905498395, 6.782729805014, 1.531519285722, 0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0, 9, 0.0, 0.0, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605, 6.770194986072, 4849, 6.898328690808, 28), [(0.0, 1.0, 0.0), (-326, 0.937259430331, 326), (-874, 0.847841225627, 874), (-874, 0.847841225627, 874), (27.029829800603, 1.005581250524, -27.029829800603), (25.029829800603, 1.005166147349, -25.029829800603), (-83, 0.983242479305, 83), (9, 1.001851470891, -9), (-2, 0.999589490969, 2), (-1731.417244099215, 0.737720374266, 1731.417244099215), (-782, 0.861641896674, 782), (-48.244506464374, 0.990190705972, 48.244506464374), (13.230876850457, 1.002724213673, -13.230876850457), (393.442640524726, 1.0878895564, -393.442640524726), (-1394, 0.777458492976, 1394)], ((6.782729805014, 7.0, 1.531519285722, 4, 9), [(4, 2, 0.011560693642, 76, 0.105849582173), (5, 4, 0.023121387283, 85, 0.118384401114), (6, 12, 0.06936416185, 135, 0.188022284123), (7, 22, 0.127167630058, 136, 0.189415041783), (8, 67, 0.387283236994, 195, 0.271587743733), (9, 66, 0.381502890173, 91, 0.126740947075)], [('checks', 43, 0.059888579387, 4, '0001', 172, 0.035318275154), ('Check', 33, 0.045961002786, 4, '0000', 132, 0.027104722793), ('root', 23, 0.032033426184, 5, '00110', 115, 0.023613963039), ('append', 22, 0.030640668524, 5, '00101', 110, 0.022587268994), ('str', 21, 0.029247910864, 5, '00111', 105, 0.021560574949), ('FAIL', 19, 0.026462395543, 5, '00100', 95, 0.019507186858), ('WARN', 14, 0.019498607242, 6, '010010', 84, 0.017248459959), ('PASS', 13, 0.018105849582, 6, '010000', 78, 0.016016427105), ('group', 13, 0.018105849582, 6, '010110', 78, 0.016016427105), ('Path', 12, 0.016713091922, 6, '010001', 72, 0.014784394251)], [('ImportError', 1, 0.00139275766, 9, '111000011', 9, 0.001848049281), ('Iterable', 1, 0.00139275766, 9, '111000100', 9, 0.001848049281), ('ModuleNotFoundError', 1, 0.00139275766, 9, '111000101', 9, 0.001848049281), ('ParseError', 1, 0.00139275766, 9, '111000111', 9, 0.001848049281), ('SystemExit', 1, 0.00139275766, 9, '111001011', 9, 0.001848049281), ('X_OK', 1, 0.00139275766, 9, '111001111', 9, 0.001848049281), ('__class__', 1, 0.00139275766, 9, '111010000', 9, 0.001848049281), ('__file__', 1, 0.00139275766, 9, '111010001', 9, 0.001848049281), ('access', 1, 0.00139275766, 9, '111010011', 9, 0.001848049281), ('allow_unbuilt_plugin', 1, 0.00139275766, 9, '111010100', 9, 0.001848049281)], [(4, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (5, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (6, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (7, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (8, True, 4936, 6.874651810585, 0.091922005571, 1.013552361396, 0.0, 138), (9, True, 4870, 6.782729805014, 0.0, 1.0, 0.0, 66), (10, True, 4870, 6.782729805014, 0.0, 1.0, 0.0, 0), (11, True, 4870, 6.782729805014, 0.0, 1.0, 0.0, 0), (12, True, 4870, 6.782729805014, 0.0, 1.0, 0.0, 0), (16, True, 4870, 6.782729805014, 0.0, 1.0, 0.0, 0)], True), [(1, 'PASS', 13, 6, '010000'), (2, 'WARN', 14, 6, '010010'), (3, 'FAIL', 19, 5, '00100'), (4, 'REQUIRED_FILES', 2, 9, '111001000'), (5, 'REQUIRED_MODULES', 2, 9, '111001001'), (6, 'TOOLS', 2, 9, '111001100'), (7, 'COLOUR_GROUPS', 2, 9, '110111111'), (8, 'COLOUR_MIN_COUNT', 2, 9, '111000000'), (9, 'dataclass', 1, 9, '111100001'), (10, 'Check', 33, 4, '0000')], [(709, 'print', 3, 8, '10111111'), (710, 'render_text', 2, 8, '11000001'), (711, 'root', 23, 5, '00110'), (712, 'checks', 43, 4, '0001'), (713, 'strict', 4, 8, '11001101'), (714, 'args', 7, 7, '0111001'), (715, 'failed', 5, 7, '0111110'), (716, '__name__', 2, 9, '111010010'), (717, 'SystemExit', 1, 9, '111001011'), (718, 'main', 2, 8, '10110100')], (), (), [(1, 6, 6.0, 0.0, 0.0), (2, 12, 6.0, 0.0, 1.0), (4, 26, 6.5, 0.5, 1.083333333333), (8, 62, 7.75, 1.25, 1.192307692308), (16, 109, 6.8125, -0.9375, 0.879032258065), (32, 220, 6.875, 0.0625, 1.009174311927), (64, 450, 7.03125, 0.15625, 1.022727272727), (128, 873, 6.8203125, -0.2109375, 0.97), (256, 1708, 6.671875, -0.1484375, 0.978235967927), (718, 4870, 6.782729805014, 0.110854805014, 1.016615240096)], [(8, 6.874651810585, 0.091922005571, 1.013552361396, 0.0, 1), (8, 6.874651810585, 0.091922005571, 1.013552361396, 0.0, 1), (9, 6.782729805014, 0.0, 1.0, 0.0, 1), (11, 6.782729805014, 0.0, 1.0, 0.0, 1), (12, 6.782729805014, 0.0, 1.0, 0.0, 1), (16, 6.782729805014, 0.0, 1.0, 0.0, 1), (10, 6.782729805014, 0.0, 1.0, 0.0, 1), (10, 6.782729805014, 0.0, 1.0, 0.0, 1), (10, 6.782729805014, 0.0, 1.0, 0.0, 1), (10, 6.782729805014, 0.0, 1.0, 0.0, 1), (10, 6.472144846797, -0.310584958217, 0.954209445585, 0.0, 1), (10, 6.527326440177, -0.255403364837, 0.962345048059, 0.0, 1), (10, 6.472144846797, -0.310584958217, 0.954209445585, 0.0, 1), (10, 4.16713091922, -2.615598885794, 0.614373716632, 0.0, 1), (10, 5.842618384401, -0.940111420613, 0.861396303901, 0.0, 1), (10, 6.57938718663, -0.203342618384, 0.970020533881, 0.0, 1)], 0.6107434329284556, [], [(6.78859527121, 0.005865466196, 1.000864764831, 10), (6.776847977685, -0.005881827329, 0.999132822993, 10)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.781557082609, 19.408121055678, 4.692741566437, 3361.070678535174, 4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.153244888302, 1.022719493603, 0.115598885794, 1.01704312115, 2.636990114066), (21.254916197494, 4.151171552472, 21.217270194986, 4.128131416838, 365.74795093823), (0.025111183566, 1.003722886817, -0.012534818942, 0.998151950719, 0.432105393861), (4842.254916197494, 718.893959211947, 4842.217270194986, 714.903901437372, 83324.00829360238), (0.040431517828, 1.005994220237, 0.00278551532, 1.000410677618, 0.695732914755), (598.254916197494, 89.69495675876, 598.217270194986, 89.197125256674, 10294.583507403117), (2.449090632172, 1.363092691489, 2.411444629665, 1.355527154846, 42.143185701419), (24.254916197494, 4.595939933093, 24.217270194986, 4.570431211499, 417.371012756938), (1.126782492759, 1.167052408206, 1.089136490251, 1.160574948665, 19.38932075997), (-5.870431991921, 0.129672489801, -5.908077994429, 0.128952772074, -101.016557873823), (0.104838908447, 1.015543010512, 0.067192905939, 1.0099064695, 1.804035150589), (0.019218597424, 1.002849274818, -0.018427405084, 0.997283187505, 0.330707614289), (-4.94424814791, 0.266984919287, -4.981894150418, 0.265503080082, -85.079075928864), (-0.510324248919, 0.924341303405, -0.547970251427, 0.919210956771, -8.781500083184), (-5.945361966623, 0.118563661965, -5.983007969131, 0.117905601266, -102.305929445858), (1.979150180781, 1.293421140305, 1.941504178273, 1.286242299795, 34.056597376985), (-1.472593310173, 0.781679019373, -1.510239312681, 0.777340487371, -25.339925161621), (0.037646002508, 1.005581250524, 0.0, 1.0, 0.647800638229), (-6.707437799998, 0.005581250524, -6.745083802506, 0.00555027306, -115.419492064818), (0.491684999722, 1.072895313701, 0.454038997214, 1.066940451745, 8.460761711998), (1.254916197494, 1.186049014992, 1.217270194986, 1.179466119097, 21.594205480175), (0.0, 1.0, -0.037646002508, 0.99444972694, 0.0), (0.00278551532, 1.000412969713, -0.034860487187, 0.994860404558, 0.047932276526), (0.435776669888, 1.06460656126, 0.39813066738, 1.058697704144, 7.498708656262), (-0.424755749412, 0.937027357725, -0.46240175192, 0.931826600025, -7.30906410325), (0.117028987895, 1.017350264477, 0.079382985388, 1.011703692712, 2.013798225568), (-0.149010983907, 0.977908208664, -0.186656986415, 0.972480551079, -2.564134411302), (0.152263316386, 1.022573969552, 0.114617313878, 1.016898404798, 2.620099531505), (0.121880812774, 1.018069577242, 0.084234810266, 1.012419013095, 2.097286910775), (0.0, 1.0, -0.037646002508, 0.99444972694, 0.0), (0.118854667432, 1.017620932654, 0.081208664924, 1.011972858607, 2.045213948088), (-0.288570643003, 0.957217634139, -0.326216645511, 0.951904814892, -4.965633380939), (0.228275469108, 1.03384323691, 0.1906294666, 1.028105124644, 3.928092884478), (-0.15750412887, 0.976649047887, -0.195150131378, 0.971228378988, -2.71028179379), (0.092653593457, 1.013736462907, 0.055007590949, 1.008109948727, 1.594354060915), (-0.014538473218, 0.99784458227, -0.052184475726, 0.992306272367, -0.250173500568), (-0.146929002471, 0.978216875168, -0.184575004979, 0.972787504399, -2.528308325846), (0.212411400053, 1.031491291476, 0.174765397545, 1.025766233149, 3.655108945308), (0.172801912976, 1.025618942334, 0.135155910468, 1.019926477149, 2.973521278643), (0.158849406816, 1.023550397811, 0.121203404308, 1.017869413613, 2.733430915973), (0.19707867481, 1.029218121017, 0.159432672302, 1.023505679407, 3.391268204292), (0.170808028319, 1.025323336718, 0.133162025811, 1.019632512224, 2.939211135014), (0.290845648221, 1.043119649323, 0.253199645714, 1.037330050436, 5.004780959279), (-6.686970240576, 0.008615691611, -6.724616243084, 0.00856787217, -115.067292703047), (0.232103237456, 1.03441072702, 0.194457234949, 1.028669465029, 3.99395992518), (-6.722930859202, 0.003284309573, -6.76057686171, 0.003266080758, -115.686091782503), (-5.324541704921, 0.210604069449, -5.362187707429, 0.209435159357, -91.623048529806), (-0.719959631908, 0.893261573468, -0.757605634415, 0.888303727821, -12.388840194979), (-6.658682846018, 0.012809471167, -6.696328848526, 0.012738375104, -114.580532063726)], [(82.884477207213, 1.772681749895, 80.048547349416, 1.72702330297), (82.131415982723, 1.765661416482, 79.295486124927, 1.720183790239), (83.17769237595, 1.775415217214, 80.341762518154, 1.729686365169), (200.55717355848, 2.869672983902, 197.721243700684, 2.795759653642), (144.275553475717, 2.344993548647, 141.439623617921, 2.284594233606), (66.731415982723, 1.622096549461, 63.895486124927, 1.580316681634), (66.731415982723, 1.622096549461, 63.895486124927, 1.580316681634), (106.674312918656, 1.994459970698, 103.83838306086, 1.94308924681), (98.764746985081, 1.920723880994, 95.928817127285, 1.871252356067), (89.051457875514, 1.830172773243, 86.215528017718, 1.783033546795), (76.208520857169, 1.710445854724, 73.372590999373, 1.666390399604), (-81.114733810244, 0.243816495264, -83.95066366804, 0.237536584892), (-100.81228135932, 0.060188196918, -103.648211217116, 0.058637947081), (-107.027636942068, 0.002246203559, -109.863566799865, 0.002188348749)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.075770020534, 0.075770020534, 9.0, 9.0, 9.0), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.171252566735, 0.247022587269, 8.510204081633, 8.510204081633, 8.510204081633), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.123203285421, 0.37022587269, 8.0, 8.0, 8.0), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.118275154004, 0.488501026694, 8.0, 8.0, 8.0), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.05749486653, 0.545995893224, 7.0, 7.0, 7.0), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.043121149897, 0.589117043121, 7.0, 7.0, 7.0), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.060369609856, 0.649486652977, 7.0, 7.0, 7.0), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.034496919918, 0.683983572895, 7.0, 7.0, 7.0), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.011088295688, 0.695071868583, 6.0, 6.0, 6.0), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.06160164271, 0.756673511294, 6.0, 6.0, 6.0), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.243326488706, 1.0, 5.0, 5.333333333333, 5.0)], [('Check', 33, 0.045961002786, 4.443445914465, (4, '0000', 132, 0.027104722793), 0.14155814241, 0.030277641617, 6.786610878661, 0.003881073647, 1.000572199359, 6.748264499571, 0.003180697065, 0.003881073647, 6.823357664234, 0.04062785922, 1.00598989793, 6.788085771794, 0.043001969288, 0.04062785922), ('FAIL', 19, 0.026462395543, 5.239912520379, (5, '00100', 95, 0.019507186858), 0.096112230094, 0.020557289099, 6.785216178522, 0.002486373508, 1.000366574164, 6.747130562041, 0.002046759535, 0.002486373508, 6.785407725322, 0.002677920308, 1.000394814534, 6.747305510425, 0.002221707919, 0.002677920308), ('Optional', 3, 0.004178272981, 7.902877533102, (8, '10011100', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('PASS', 13, 0.018105849582, 5.787400315682, (6, '010000', 78, 0.016016427105), 0.072631981547, 0.015535136798, 6.783821478382, 0.001091673368, 1.000160948969, 6.746341431773, 0.001257629266, 0.001091673368, 6.774468085106, -0.008261719908, 0.99878194766, 6.736382627783, -0.008701174723, -0.008261719908), ('Path', 12, 0.016713091922, 5.902877533102, (6, '010001', 72, 0.014784394251), 0.068382667174, 0.014626257835, 6.783821478382, 0.001091673368, 1.000160948969, 6.746173559913, 0.001089757407, 0.001091673368, 6.773371104816, -0.009358700198, 0.998620216275, 6.735083262681, -0.010000539825, -0.009358700198), ('WARN', 14, 0.019498607242, 5.680485111765, (6, '010010', 84, 0.017248459959), 0.076774054808, 0.016421078134, 6.783821478382, 0.001091673368, 1.000160948969, 6.746496363775, 0.001412561269, 0.001091673368, 6.775568181818, -0.007161623196, 0.99894413851, 6.737846384011, -0.007237418495, -0.007161623196), ('action', 4, 0.005571030641, 7.487840033823, (8, '10011101', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('add_argument', 5, 0.006963788301, 7.165911938936, (7, '0111000', 35, 0.007186858316), 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, -0.000303026771, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, -0.012743830259), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (8, '10011110', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('append', 22, 0.030640668524, 5.028408415186, (5, '00101', 110, 0.022587268994), 0.106795816915, 0.022842384166, 6.785216178522, 0.002486373508, 1.000366574164, 6.747433012532, 0.002349210026, 0.002486373508, 6.793103448276, 0.010373643262, 1.001529420095, 6.754449992292, 0.009366189786, 0.010373643262), ('arg', 3, 0.004178272981, 7.902877533102, (8, '10011111', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('args', 7, 0.009749303621, 6.680485111765, (7, '0111001', 49, 0.010061601643), 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, -0.000303026771, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, -0.013390845802), ('argv', 3, 0.004178272981, 7.902877533102, (8, '10100000', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('attrib', 3, 0.004178272981, 7.902877533102, (8, '10100001', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('b', 7, 0.009749303621, 6.680485111765, (7, '0111010', 49, 0.010061601643), 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, -0.000303026771, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, -0.013390845802), ('base', 3, 0.004178272981, 7.902877533102, (8, '10100010', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('bool', 4, 0.005571030641, 7.487840033823, (8, '10100011', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('c', 6, 0.008356545961, 6.902877533102, (7, '0111011', 42, 0.008624229979), 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, -0.000303026771, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, -0.013066883666), ('cand', 4, 0.005571030641, 7.487840033823, (8, '10100100', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('candidates', 4, 0.005571030641, 7.487840033823, (8, '10100101', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('check', 10, 0.013927576602, 6.165911938936, (6, '010011', 60, 0.012320328542), 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.001091673368, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, -0.011543364336), ('checks', 43, 0.059888579387, 4.061575279121, (4, '0001', 172, 0.035318275154), 0.168602488154, 0.03606211289, 6.786610878661, 0.003881073647, 1.000572199359, 6.748804313737, 0.003720511231, 0.003881073647, 6.865185185185, 0.082455380171, 1.012156665906, 6.826936892481, 0.081853089975, 0.082455380171), ('colour', 7, 0.009749303621, 6.680485111765, (7, '0111100', 49, 0.010061601643), 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, -0.000303026771, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, -0.013390845802), ('counts', 10, 0.013927576602, 6.165911938936, (6, '010100', 60, 0.012320328542), 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.001091673368, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, -0.011543364336), ('detail', 10, 0.013927576602, 6.165911938936, (6, '010101', 60, 0.012320328542), 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.001091673368, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, -0.011543364336), ('diffuse', 4, 0.005571030641, 7.487840033823, (8, '10100110', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('exc', 4, 0.005571030641, 7.487840033823, (8, '10100111', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('expected', 5, 0.006963788301, 7.165911938936, (7, '0111101', 35, 0.007186858316), 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, -0.000303026771, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, -0.012743830259), ('failed', 5, 0.006963788301, 7.165911938936, (7, '0111110', 35, 0.007186858316), 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, -0.000303026771, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, -0.012743830259), ('found', 3, 0.004178272981, 7.902877533102, (8, '10101010', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('g', 6, 0.008356545961, 6.902877533102, (7, '0111111', 42, 0.008624229979), 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, -0.000303026771, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, -0.013066883666), ('get', 4, 0.005571030641, 7.487840033823, (8, '10101011', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('group', 13, 0.018105849582, 5.787400315682, (6, '010110', 78, 0.016016427105), 0.072631981547, 0.015535136798, 6.783821478382, 0.001091673368, 1.000160948969, 6.746341431773, 0.001257629266, 0.001091673368, 6.774468085106, -0.008261719908, 0.99878194766, 6.736382627783, -0.008701174723, -0.008261719908), ('help', 5, 0.006963788301, 7.165911938936, (7, '1000000', 35, 0.007186858316), 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, -0.000303026771, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, -0.012743830259), ('hint', 5, 0.006963788301, 7.165911938936, (7, '1000001', 35, 0.007186858316), 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, -0.000303026771, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, -0.012743830259), ('is_file', 10, 0.013927576602, 6.165911938936, (6, '010111', 60, 0.012320328542), 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.001091673368, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, -0.011543364336), ('join', 3, 0.004178272981, 7.902877533102, (8, '10101111', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('len', 4, 0.005571030641, 7.487840033823, (8, '10110001', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('line', 3, 0.004178272981, 7.902877533102, (8, '10110010', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('lines', 6, 0.008356545961, 6.902877533102, (7, '1000010', 42, 0.008624229979), 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, -0.000303026771, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, -0.013066883666), ('link', 7, 0.009749303621, 6.680485111765, (7, '1000011', 49, 0.010061601643), 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, -0.000303026771, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, -0.013390845802), ('list', 12, 0.016713091922, 5.902877533102, (6, '011000', 72, 0.014784394251), 0.068382667174, 0.014626257835, 6.783821478382, 0.001091673368, 1.000160948969, 6.746173559913, 0.001089757407, 0.001091673368, 6.773371104816, -0.009358700198, 0.998620216275, 6.735083262681, -0.010000539825, -0.009358700198), ('m', 3, 0.004178272981, 7.902877533102, (8, '10110011', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('matched', 6, 0.008356545961, 6.902877533102, (7, '1000100', 42, 0.008624229979), 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, -0.000303026771, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, -0.013066883666), ('minimum', 3, 0.004178272981, 7.902877533102, (8, '10110111', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('missing', 4, 0.005571030641, 7.487840033823, (8, '10111000', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('model', 3, 0.004178272981, 7.902877533102, (8, '10111001', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('name', 12, 0.016713091922, 5.902877533102, (6, '011001', 72, 0.014784394251), 0.068382667174, 0.014626257835, 6.783821478382, 0.001091673368, 1.000160948969, 6.746173559913, 0.001089757407, 0.001091673368, 6.773371104816, -0.009358700198, 0.998620216275, 6.735083262681, -0.010000539825, -0.009358700198), ('ok', 5, 0.006963788301, 7.165911938936, (7, '1000101', 35, 0.007186858316), 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, -0.000303026771, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, -0.012743830259), ('os', 3, 0.004178272981, 7.902877533102, (8, '10111010', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('p', 4, 0.005571030641, 7.487840033823, (8, '10111011', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('parser', 7, 0.009749303621, 6.680485111765, (7, '1000110', 49, 0.010061601643), 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, -0.000303026771, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, -0.013390845802), ('path', 10, 0.013927576602, 6.165911938936, (6, '011010', 60, 0.012320328542), 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.001091673368, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, -0.011543364336), ('plugin', 4, 0.005571030641, 7.487840033823, (8, '10111110', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('print', 3, 0.004178272981, 7.902877533102, (8, '10111111', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('proc', 8, 0.011142061281, 6.487840033823, (7, '1000111', 56, 0.011498973306), 0.050106161865, 0.01071712574, 6.782426778243, -0.000303026771, 0.999955323774, 6.745312630125, 0.000228827618, -0.000303026771, 6.769014084507, -0.013715720507, 0.997977846545, 6.731817504412, -0.013266298094, -0.013715720507), ('r', 7, 0.009749303621, 6.680485111765, (7, '1001000', 49, 0.010061601643), 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, -0.000303026771, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, -0.013390845802), ('readme', 3, 0.004178272981, 7.902877533102, (8, '11000000', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('rel', 9, 0.012534818942, 6.317915032381, (6, '011011', 54, 0.011088295688), 0.054893043072, 0.011740984002, 6.783821478382, 0.001091673368, 1.000160948969, 6.745564805114, 0.000481002608, 0.001091673368, 6.770098730606, -0.012631074407, 0.998137759461, 6.732308038576, -0.01277576393, -0.012631074407), ('returncode', 4, 0.005571030641, 7.487840033823, (8, '11000101', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('rgb', 8, 0.011142061281, 6.487840033823, (7, '1001001', 56, 0.011498973306), 0.050106161865, 0.01071712574, 6.782426778243, -0.000303026771, 0.999955323774, 6.745312630125, 0.000228827618, -0.000303026771, 6.769014084507, -0.013715720507, 0.997977846545, 6.731817504412, -0.013266298094, -0.013715720507), ('root', 23, 0.032033426184, 4.964278077766, (5, '00110', 115, 0.023613963039), 0.110226229975, 0.023576109655, 6.785216178522, 0.002486373508, 1.000366574164, 6.74752450437, 0.002440701863, 0.002486373508, 6.795683453237, 0.012953648223, 1.00190979865, 6.757046075386, 0.01196227288, 0.012953648223), ('run', 4, 0.005571030641, 7.487840033823, (8, '11000111', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('s', 6, 0.008356545961, 6.902877533102, (7, '1001010', 42, 0.008624229979), 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, -0.000303026771, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, -0.013066883666), ('shutil', 3, 0.004178272981, 7.902877533102, (8, '11001000', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('spec', 4, 0.005571030641, 7.487840033823, (8, '11001001', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('st_size', 3, 0.004178272981, 7.902877533102, (8, '11001010', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('stat', 3, 0.004178272981, 7.902877533102, (8, '11001011', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('status', 5, 0.006963788301, 7.165911938936, (7, '1001011', 35, 0.007186858316), 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, -0.000303026771, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, -0.012743830259), ('str', 21, 0.029247910864, 5.095522611044, (5, '00111', 105, 0.021560574949), 0.103302074872, 0.022095113344, 6.785216178522, 0.002486373508, 1.000366574164, 6.747337160717, 0.002253358211, 0.002486373508, 6.790530846485, 0.007801041471, 1.001150133014, 6.751958449588, 0.006874647082, 0.007801041471), ('strict', 4, 0.005571030641, 7.487840033823, (8, '11001101', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('subprocess', 4, 0.005571030641, 7.487840033823, (8, '11001111', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('tail', 3, 0.004178272981, 7.902877533102, (8, '11010011', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('text', 5, 0.006963788301, 7.165911938936, (7, '1001100', 35, 0.007186858316), 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, -0.000303026771, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, -0.012743830259), ('tool', 4, 0.005571030641, 7.487840033823, (8, '11010101', 32, 0.006570841889), 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, -0.001697726911, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, -0.012421681765), ('tuple', 3, 0.004178272981, 7.902877533102, (8, '11010111', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('validator', 3, 0.004178272981, 7.902877533102, (8, '11011001', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('visual', 3, 0.004178272981, 7.902877533102, (8, '11011010', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('visuals', 3, 0.004178272981, 7.902877533102, (8, '11011011', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('w', 3, 0.004178272981, 7.902877533102, (8, '11011100', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('which', 3, 0.004178272981, 7.902877533102, (8, '11011101', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986), ('world', 8, 0.011142061281, 6.487840033823, (7, '1001101', 56, 0.011498973306), 0.050106161865, 0.01071712574, 6.782426778243, -0.000303026771, 0.999955323774, 6.745312630125, 0.000228827618, -0.000303026771, 6.769014084507, -0.013715720507, 0.997977846545, 6.731817504412, -0.013266298094, -0.013715720507), ('wrong', 3, 0.004178272981, 7.902877533102, (8, '11011110', 24, 0.004928131417), 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, -0.001697726911, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, -0.010701832986)], (83, (-0.008977505544, -0.011543364336, -0.013715720507, 0.082455380171), (-0.000588688246, -0.001697726911, -0.001697726911, 0.003881073647)), ((0, 71, 6, 2, 4, 0), ([], ['Optional', 'action', 'add_argument', 'allow_unbuilt', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'm', 'matched', 'minimum', 'missing', 'model', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], ['PASS', 'Path', 'WARN', 'group', 'list', 'name'], ['FAIL', 'str'], ['Check', 'append', 'checks', 'root'], []), [('checks', 43, 4.061575279121, 4, 0.082455380171, 0.003881073647), ('Check', 33, 4.443445914465, 4, 0.04062785922, 0.003881073647), ('root', 23, 4.964278077766, 5, 0.012953648223, 0.002486373508), ('append', 22, 5.028408415186, 5, 0.010373643262, 0.002486373508), ('str', 21, 5.095522611044, 5, 0.007801041471, 0.002486373508), ('FAIL', 19, 5.239912520379, 5, 0.002677920308, 0.002486373508), ('WARN', 14, 5.680485111765, 6, -0.007161623196, 0.001091673368), ('PASS', 13, 5.787400315682, 6, -0.008261719908, 0.001091673368), ('group', 13, 5.787400315682, 6, -0.008261719908, 0.001091673368), ('Path', 12, 5.902877533102, 6, -0.009358700198, 0.001091673368)], [('Optional', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('arg', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('argv', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('attrib', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('base', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('found', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('join', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('line', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('m', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911), ('minimum', 3, 7.902877533102, 8, -0.010701832986, -0.001697726911)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-package-merge inventory")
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
