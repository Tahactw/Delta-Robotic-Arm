import ast,collections,math,os,unittest
# Distinct case-sensitively; ZLIB-model item-sequence profile (CMF 0x78, FLG 0x9C for FLEVEL=2).
# Prefix/spectrum attribution labelled per issue method (container/table in full, token shares).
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
 def xz(seq,chunk_size=4096,W=4096,min_match=2,max_match=273,no_overlap=False,lazy=False,tie_largest=False,no_ring=False,dict_reset_each=False,no_props_reset=False,uncompressed_only=False,lzma_only=False,container_excluded=False,no_index_footer_check=False,header_excluded=False,lit_no_plus2=False):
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
   ring=[]; ctoks=[]; i=cs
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
 def gzip_model(seq,W=32768,min_match=3,max_match=258,no_overlap=False,lazy=False,tie_largest=False,fixed_huffman=False,stored=False,static_only=False,container_excluded=False,header_excluded=False,trailer_excluded=False,table_excluded=False,multi_member=False,fname_variant=False,stem="target",header_bits=80,trailer_bits=64,fdict=False,flevel=2,cinfo=None):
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
  header=0 if (header_excluded or container_excluded) else header_bits+(8*(len(stem)+1)+72+16 if fname_variant else 0)+(32 if fdict else 0)
  trailer=0 if (trailer_excluded or container_excluded) else trailer_bits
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
 Bgzip0=gzip_model(x)[0]
 _gz=zlib_model(x)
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
 _lo=zlib_model(x,static_only=True)
 lit_only=_lo[0]
 stored=8+8*N
 blocks=math.ceil(len(zs_seqs)/8) if zs_seqs else 0
 full_blocks=len(zs_seqs)//8
 partial=1 if len(zs_seqs)%8 else 0
 matches=[t for t in zs_seqs if t[1]=="match"]
 ls_dist=collections.Counter(t[4][1] for t in matches)
 ds_dist=collections.Counter(t[4][2] for t in matches)
 extra_dist=collections.Counter(t[4][3]+t[4][4] for t in matches)
 rle_dist=collections.Counter(sym for sym,extra in gz_rle)
 chunks=1
 chunk_profile=[(0,N,len(zs_seqs),sum(1 for t in zs_seqs if t[1]=="lit"),len(matches),Blz0)]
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
  chunks,len(zs_seqs),sum(1 for t in zs_seqs if t[1]=='lit'),len(matches),len(ls_dist),len(ds_dist),len(rle_dist),sum(rle_dist.values()),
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
  Blzo0/N if N else 0.0,Blzma0/N if N else 0.0,Blzf0/N if N else 0.0,Blzjb0/N if N else 0.0,Blzrw0/N if N else 0.0,Blznt10/N if N else 0.0,Blzx0/N if N else 0.0,Bbzip20/N if N else 0.0,Bxz0/N if N else 0.0,Bgzip0/N if N else 0.0))
 totals=(Bgzip0,Bxz0,Bbzip20,Blzx0,Blznt10,Blzrw0,Blzjb0,Blzf0,Blzma0,Blzo0,Bsnap0,Blz40,Bzstd0,Bbrot0,Bdef0,Blzss0,Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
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
  tuple(sorted(ls_dist.items())),tuple(sorted(ds_dist.items())),
  tuple(sorted(extra_dist.items())),tuple(sorted(rle_dist.items())),
  dist_counts(gz_lens[0]),dist_counts(gz_lens[1]))
 cum=0; tok_rows=[]
 for idx,((start,kind,val,ell,meta),(ch,raw)) in enumerate(zip(zs_seqs,zs_charges)):
  cum+=ch
  tok_rows.append((idx+1,kind,ell,val,meta[1],r12(ch),r12(cum)))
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
  out=zlib_model(seq,**kw)
  B2,header,payload,toks=out[0],out[1],out[2],out[3]
  ok2=out[6]
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,header,payload,len(toks),
   sum(1 for t in toks if t[1]=="lit"),sum(1 for t in toks if t[1]=="match"),
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,W=64),var_row(x,W=1024),var_row(x,W=4096),var_row(x,W=65536),
  var_row(x,min_match=2),var_row(x,min_match=4),
  var_row(x,max_match=16),var_row(x,max_match=64),var_row(x,max_match=1024),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),var_row(x,fixed_huffman=True),
  var_row(x,stored=True),var_row(x,static_only=True),
  var_row(x,container_excluded=True),var_row(x,header_excluded=True),
  var_row(x,trailer_excluded=True),var_row(x,table_excluded=True),
  var_row(x,multi_member=True),var_row(x,fdict=True),
  var_row(x,flevel=0),var_row(x,flevel=1),var_row(x,flevel=3),
  var_row(x,cinfo=0),var_row(x,cinfo=3),var_row(x,cinfo=6),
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
  out=zlib_model(seq2); B2=out[0]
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
 ent_comps=[(Bgzip0/N)*math.log(2),(Bxz0/N)*math.log(2),(Bbzip20/N)*math.log(2),(Blzx0/N)*math.log(2),(Blznt10/N)*math.log(2),(Blzrw0/N)*math.log(2),(Blzjb0/N)*math.log(2),(Blzf0/N)*math.log(2),(Blzma0/N)*math.log(2),(Blzo0/N)*math.log(2),(Bsnap0/N)*math.log(2),(Blz40/N)*math.log(2),(Bzstd0/N)*math.log(2),(Bbrot0/N)*math.log(2),(Bdef0/N)*math.log(2),(Blzss0/N)*math.log(2),(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=zlib_model(seq2); B2=out[0]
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 4984, 6.941504178273, 0.196420375767, 1.02912052415, 0.971703485192, 141.029829800603, 656, 4328, 0.131621187801, 0.868378812199, 6.027855153203, 16, 74, 533, 4319, 9, 1, 32, 184, 181, 656, 0.003210272873, 0.014847512039, 0.106942215088, 0.866573033708, 0.001805778491, 0.000200642055, 0.006420545746, 0.036918138042, 0.036316211878, 0.131621187801, 573, 531, 42, 72, 71, 1, 531, 187, 1, 573, 531, 42, 7, 16, 11, 184, 5744, 760, 5384, 400, 5752, 768, 5744, 760, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605, 6.770194986072, 4849, 6.898328690808, 28, 6.782729805014, 8.532033426184, 8.994428969359, 9.545961002786, 8.392757660167, 7.505571030641, 7.25069637883, 7.505571030641, 7.465181058496, 10.99721448468, 7.774373259053, 7.598885793872, 7.398328690808, 7.509749303621, 8.818941504178, 7.376044568245, 7.699164345404, 7.654596100279, 7.676880222841, 7.236768802228, 7.759052924791, 8.646239554318, 7.075208913649), [(-96, 0.981102362205, 96), (-1224, 0.802835051546, 1224), (-587, 0.894632920481, 587), (-212, 0.959199384142, 212), (-528, 0.904208998549, 528), (-512, 0.906841339156, 512), (-544, 0.901591895803, 544), (-312, 0.941087613293, 312), (-1348, 0.787113076437, 1348), (-408, 0.924332344214, 408), (-328, 0.938253012048, 328), (-472, 0.91348973607, 472), (-598, 0.89286993909, 598), (-2912, 0.631205673759, 2912), (-376, 0.929850746269, 376), (-405, 0.924846910373, 405), (-222, 0.957356895889, 222), (-405, 0.924846910373, 405), (-1042, 0.827082641885, 1042), (-1142, 0.813581456089, 1142), (-1474, 0.771755961598, 1474), (-1870, 0.727166618033, 1870), (114, 1.02340862423, -114), (31, 1.00625883303, -31), (114.0, 1.02340862423, -114.0), (-212, 0.959199384142, 212), (-760, 0.867688022284, 760), (-760, 0.867688022284, 760), (141.029829800603, 1.02912052415, -141.029829800603), (139.029829800603, 1.028695703981, -139.029829800603), (123, 1.025303435507, -123), (112, 1.022988505747, -112), (-1617.417244099215, 0.754989393294, 1617.417244099215), (-668, 0.881811748054, 668), (65.755493535626, 1.013369708124, -65.755493535626), (127.230876850457, 1.026196607997, -127.230876850457), (507.442640524726, 1.11335555423, -507.442640524726), (-1280, 0.795657726692, 1280)], ([(3, 19, 0.452380952381), (4, 9, 0.214285714286), (5, 9, 0.214285714286), (6, 2, 0.047619047619), (8, 1, 0.02380952381), (13, 1, 0.02380952381), (16, 1, 0.02380952381)], [(3, 1, 0.02380952381), (4, 2, 0.047619047619), (5, 3, 0.071428571429), (6, 3, 0.071428571429), (7, 2, 0.047619047619), (8, 2, 0.047619047619), (9, 3, 0.071428571429), (10, 1, 0.02380952381), (11, 1, 0.02380952381), (13, 2, 0.047619047619), (16, 1, 0.02380952381), (22, 1, 0.02380952381), (26, 1, 0.02380952381), (28, 1, 0.02380952381), (35, 1, 0.02380952381), (45, 1, 0.02380952381), (49, 1, 0.02380952381), (77, 1, 0.02380952381), (83, 1, 0.02380952381), (84, 1, 0.02380952381), (94, 1, 0.02380952381), (98, 1, 0.02380952381), (104, 1, 0.02380952381), (105, 1, 0.02380952381), (117, 1, 0.02380952381), (139, 1, 0.02380952381), (155, 2, 0.047619047619), (269, 1, 0.02380952381), (276, 1, 0.02380952381), (424, 1, 0.02380952381), (600, 1, 0.02380952381)], (4.452380952381, 4.0, 2.527961544241, 3, 16), (74.97619047619, 19.0, 119.774686906636, 3, 600), [('root', 18), ('str', 16), ('checks', 15), ('FAIL', 12), ('Path', 11), ('group', 11), ('detail', 10), ('name', 10), ('Check', 9), ('PASS', 9)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('OSError', 1), ('ParseError', 1), ('SystemExit', 1), ('TimeoutExpired', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1)], True, ((0, 718, 573, 531, 42, 4984),), ((257, 19), (258, 9), (259, 9), (260, 2), (262, 1), (266, 1), (267, 1)), ((2, 1), (3, 2), (4, 6), (5, 4), (6, 5), (7, 3), (8, 1), (9, 2), (10, 2), (11, 1), (12, 4), (13, 4), (14, 3), (16, 2), (17, 1), (18, 1)), ((0, 2), (1, 11), (2, 8), (3, 3), (4, 3), (5, 7), (6, 4), (7, 3), (8, 1)), ((0, 2), (3, 3), (4, 7), (5, 10), (6, 16), (7, 27), (8, 58), (9, 50), (16, 7), (17, 1), (18, 3)), [(0, 105, 0.367132867133), (5, 4, 0.013986013986), (6, 16, 0.055944055944), (7, 27, 0.094405594406), (8, 78, 0.272727272727), (9, 56, 0.195804195804)], [(0, 14, 0.466666666667), (3, 3, 0.1), (4, 7, 0.233333333333), (5, 6, 0.2)]), [(1, 'lit', 1, 'PASS', -1, 7.144851657941, 7.144851657941), (2, 'lit', 1, 'WARN', -1, 7.144851657941, 14.289703315881), (3, 'lit', 1, 'FAIL', -1, 7.144851657941, 21.434554973822), (4, 'lit', 1, 'REQUIRED_FILES', -1, 9.144851657941, 30.579406631763), (5, 'lit', 1, 'REQUIRED_MODULES', -1, 9.144851657941, 39.724258289703), (6, 'lit', 1, 'TOOLS', -1, 9.144851657941, 48.869109947644), (7, 'lit', 1, 'COLOUR_GROUPS', -1, 9.144851657941, 58.013961605585), (8, 'lit', 1, 'COLOUR_MIN_COUNT', -1, 9.144851657941, 67.158813263525), (9, 'lit', 1, 'dataclass', -1, 10.144851657941, 77.303664921466), (10, 'lit', 1, 'Check', -1, 7.144851657941, 84.448516579407)], [(564, 'lit', 1, 'print', -1, 9.144851657941, 4899.696335078535), (565, 'lit', 1, 'render_text', -1, 9.144851657941, 4908.841186736475), (566, 'lit', 1, 'root', -1, 6.144851657941, 4914.986038394415), (567, 'lit', 1, 'checks', -1, 6.144851657941, 4921.130890052355), (568, 'lit', 1, 'strict', -1, 9.144851657941, 4930.275741710296), (569, 'lit', 1, 'args', -1, 8.144851657941, 4938.420593368236), (570, 'lit', 1, 'failed', -1, 8.144851657941, 4946.565445026176), (571, 'lit', 1, '__name__', -1, 9.144851657941, 4955.710296684117), (572, 'lit', 1, 'SystemExit', -1, 10.144851657941, 4965.855148342057), (573, 'lit', 1, 'main', -1, 9.144851657941, 4974.999999999997)], (), (), [(1, 1, 7.144851657941, 7.144851657941, 663.144851657941, 0.0, 0.0), (2, 2, 14.289703315881, 7.144851657941, 335.144851657941, 0.0, 1.0), (4, 4, 30.579406631763, 7.644851657941, 171.644851657941, 0.5, 1.069980459209), (8, 8, 67.158813263525, 8.394851657941, 90.394851657941, 0.75, 1.098105239128), (16, 16, 125.317626527051, 7.832351657941, 48.832351657941, -0.5625, 0.932994646848), (32, 32, 252.635253054101, 7.894851657941, 28.394851657941, 0.0625, 1.007979723425), (64, 50, 421.242582897033, 6.581915357766, 16.831915357766, -1.312936300175, 0.83369715391), (128, 106, 886.35427574171, 6.924642779232, 12.049642779232, 0.342727421466, 1.05207107701), (256, 198, 1723.680628272251, 6.733127454188, 9.295627454188, -0.191515325044, 0.972342930726), (718, 573, 4975.0, 6.928969359331, 7.842618384401, 0.195841905143, 1.029086320803)], [(7.097493036212, 625, 4471, 619, 588, 31, 0.155988857939, 1.022471910112, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.83008356546, 633, 4271, 524, 429, 95, -0.111420612813, 0.983948635634, 1), (7.064066852368, 658, 4414, 610, 587, 23, 0.122562674095, 1.017656500803, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.963788300836, 656, 4344, 575, 532, 43, 0.022284122563, 1.003210272873, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.963788300836, 653, 4347, 573, 531, 42, 0.022284122563, 1.003210272873, 1), (7.008356545961, 52, 4980, 573, 531, 42, 0.066852367688, 1.00963081862, 1), (8.122562674095, 88, 5744, 718, 718, 0, 1.181058495822, 1.170144462279, 1), (7.49860724234, 503, 4881, 718, 718, 0, 0.557103064067, 1.08025682183, 1), (6.874651810585, 608, 4328, 573, 531, 42, -0.066852367688, 0.99036918138, 1), (6.91922005571, 640, 4328, 573, 531, 42, -0.022284122563, 0.996789727127, 1), (6.896935933148, 624, 4328, 573, 531, 42, -0.044568245125, 0.993579454254, 1), (6.206128133705, 128, 4328, 573, 531, 42, -0.735376044568, 0.894060995185, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.986072423398, 688, 4328, 573, 531, 42, 0.044568245125, 1.006420545746, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 642, 4342, 581, 541, 40, 0.0, 1.0, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 656, 4328, 573, 531, 42, 0.0, 1.0, 1), (6.941504178273, 658, 4326, 572, 528, 44, 0.0, 1.0, 1), (6.473537604457, 557, 4091, 567, 522, 45, -0.467966573816, 0.932584269663, 1), (6.546528803545, 552, 3880, 530, 487, 43, -0.394975374728, 0.943099454443, 1), (6.473537604457, 557, 4091, 567, 522, 45, -0.467966573816, 0.932584269663, 1), (5.125348189415, 509, 3171, 429, 370, 59, -1.816155988858, 0.738362760835, 1), (6.027855153203, 591, 3737, 508, 446, 62, -0.91364902507, 0.868378812199, 1), (6.495821727019, 610, 4054, 556, 503, 53, -0.445682451253, 0.935794542536, 1), (6.908077994429, 474, 2006, 288, 266, 22, -0.033426183844, 0.99518459069, 1), (7.041782729805, 480, 2048, 304, 290, 14, 0.100278551532, 1.014446227929, 1), (7.777158774373, 499, 2293, 329, 319, 10, 0.8356545961, 1.120385232745, 1), (7.487465181058, 497, 2191, 318, 306, 12, 0.545961002786, 1.078651685393, 1)], 0.6107434329284556, [], [(6.940027894003, -0.00147628427, 0.999787325019), (6.98814229249, 0.046638114217, 1.006718733148)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.904161110368, 5.993116569521, 5.378165658634, 5.016145891629, 5.321207881959, 5.305761705233, 5.336654058684, 5.112684496164, 6.112824439144, 5.205361556517, 5.128130672889, 5.267146263419, 5.388784905133, 7.622688214069, 5.174469203066, 5.202465398381, 5.025799752082, 5.202465398381, 5.817416309268, 5.913954913803, 6.234463080858, 6.616755954816, 4.701430040845, 4.781557082609, 19.408121055678, 4.692741566437, 3361.070678535174, 4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.330125111143, 1.048943070362, 0.133704735376, 1.019261637239, 5.680689673479), (1.901155751811, 1.281857988348, 1.704735376045, 1.245585874799, 32.714493634251), (1.013969122285, 1.15032713484, 0.817548746518, 1.117776886035, 17.448063560659), (0.491684999722, 1.072895313701, 0.295264623955, 1.04253611557, 8.460761711998), (0.931796420335, 1.138144528314, 0.735376044568, 1.105939004815, 16.034061403137), (0.909512297772, 1.134840770612, 0.713091922006, 1.102728731942, 15.650603190927), (0.954080542898, 1.141448286016, 0.757660167131, 1.109149277689, 16.417519615346), (0.630960765739, 1.093543799338, 0.434540389972, 1.062600321027, 10.857375538308), (2.073857701672, 1.307462110538, 1.877437325905, 1.270465489567, 35.686294778875), (0.764665501115, 1.113366345549, 0.568245125348, 1.081861958266, 13.158124811565), (0.653244888302, 1.09684755704, 0.456824512535, 1.0658105939, 11.240833750518), (0.853801991366, 1.126581376357, 0.657381615599, 1.094703049759, 14.691957660403), (1.029289456547, 1.15259846826, 0.83286908078, 1.119983948636, 17.711691081553), (4.252130682174, 1.630404425901, 4.055710306407, 1.584269662921, 73.169335022357), (0.72009725599, 1.106758830146, 0.523676880223, 1.07544141252, 12.391208387146), (0.760487228135, 1.11274689098, 0.564066852368, 1.081260032103, 13.086226396776), (0.505612576324, 1.074960162265, 0.309192200557, 1.044542536116, 8.700423094629), (0.760487228135, 1.11274689098, 0.564066852368, 1.081260032103, 13.086226396776), (1.647673857661, 1.244277744488, 1.451253481894, 1.209069020867, 28.352656470368), (1.786949623678, 1.264926230125, 1.590529247911, 1.229133226324, 30.749270296677), (2.249345166853, 1.33347920244, 2.052924791086, 1.295746388443, 38.706028200025), (2.800877200279, 1.415247205563, 2.604456824513, 1.375200642055, 48.196618952211), (0.037646002508, 1.005581250524, -0.158774373259, 0.977126805778, 0.647800638229), (0.153244888302, 1.022719493603, -0.043175487465, 0.993780096308, 2.636990114066), (21.254916197494, 4.151171552472, 21.058495821727, 4.033707865169, 365.74795093823), (0.025111183566, 1.003722886817, -0.171309192201, 0.975321027287, 0.432105393861), (4842.254916197494, 718.893959211947, 4842.058495821727, 698.55176565008, 83324.00829360238), (0.040431517828, 1.005994220237, -0.155988857939, 0.977528089888, 0.695732914755), (598.254916197494, 89.69495675876, 598.058495821727, 87.156902086677, 10294.583507403117), (2.449090632172, 1.363092691489, 2.252670256406, 1.324521918961, 42.143185701419), (24.254916197494, 4.595939933093, 24.058495821727, 4.465890850722, 417.371012756938), (1.126782492759, 1.167052408206, 0.930362116992, 1.134028892456, 19.38932075997), (-5.870431991921, 0.129672489801, -6.066852367688, 0.126003210273, -101.016557873823), (0.104838908447, 1.015543010512, -0.09158146732, 0.986806682677, 1.804035150589), (0.019218597424, 1.002849274818, -0.177201778343, 0.974472135463, 0.330707614289), (-4.94424814791, 0.266984919287, -5.140668523677, 0.259430176565, -85.079075928864), (-0.510324248919, 0.924341303405, -0.706744624686, 0.898185666026, -8.781500083184), (-5.945361966623, 0.118563661965, -6.14178234239, 0.115208723548, -102.305929445858), (1.979150180781, 1.293421140305, 1.782729805014, 1.256821829856, 34.056597376985), (-1.472593310173, 0.781679019373, -1.66901368594, 0.759560227427, -25.339925161621), (0.037646002508, 1.005581250524, -0.158774373259, 0.977126805778, 0.647800638229), (-6.707437799998, 0.005581250524, -6.903858175765, 0.005423320586, -115.419492064818), (0.491684999722, 1.072895313701, 0.295264623955, 1.04253611557, 8.460761711998), (1.254916197494, 1.186049014992, 1.058495821727, 1.152487961477, 21.594205480175), (0.0, 1.0, -0.196420375767, 0.971703485192, 0.0), (0.00278551532, 1.000412969713, -0.193634860447, 0.972104769302, 0.047932276526), (0.435776669888, 1.06460656126, 0.239356294121, 1.034481905935, 7.498708656262), (-0.424755749412, 0.937027357725, -0.621176125179, 0.910512749222, -7.30906410325), (0.117028987895, 1.017350264477, -0.079391387871, 0.988562797654, 2.013798225568), (-0.149010983907, 0.977908208664, -0.345431359674, 0.950236814557, -2.564134411302), (0.152263316386, 1.022573969552, -0.044157059381, 0.993638690081, 2.620099531505), (0.121880812774, 1.018069577242, -0.074539562993, 0.989261756375, 2.097286910775), (0.0, 1.0, -0.196420375767, 0.971703485192, 0.0), (0.118854667432, 1.017620932654, -0.077565708335, 0.988825806865, 2.045213948088), (-0.288570643003, 0.957217634139, -0.48499101877, 0.93013171118, -4.965633380939), (0.228275469108, 1.03384323691, 0.031855093341, 1.004589076448, 3.928092884478), (-0.15750412887, 0.976649047887, -0.353924504637, 0.949013283642, -2.71028179379), (0.092653593457, 1.013736462907, -0.10376678231, 0.985051254073, 1.594354060915), (-0.014538473218, 0.99784458227, -0.210958848985, 0.969609058272, -0.250173500568), (-0.146929002471, 0.978216875168, -0.343349378238, 0.950536746875, -2.528308325846), (0.212411400053, 1.031491291476, 0.015991024286, 1.002303682873, 3.655108945308), (0.172801912976, 1.025618942334, -0.023618462791, 0.996597500746, 2.973521278643), (0.158849406816, 1.023550397811, -0.037570968951, 0.994587488823, 2.733430915973), (0.19707867481, 1.029218121017, 0.000658299043, 1.000094835215, 3.391268204292), (0.170808028319, 1.025323336718, -0.025612347448, 0.996310259738, 2.939211135014), (0.290845648221, 1.043119649323, 0.094425272455, 1.01360299872, 5.004780959279), (-6.686970240576, 0.008615691611, -6.883390616343, 0.008371897565, -115.067292703047), (0.232103237456, 1.03441072702, 0.03568286169, 1.005140508566, 3.99395992518), (-6.722930859202, 0.003284309573, -6.919351234969, 0.003191375059, -115.686091782503), (-5.324541704921, 0.210604069449, -5.520962080688, 0.20464470828, -91.623048529806), (-0.719959631908, 0.893261573468, -0.916380007674, 0.867985384127, -12.388840194979), (-6.658682846018, 0.012809471167, -6.855103221785, 0.012447007777, -114.580532063726)], [(82.884477207213, 1.772681749895, 67.239168629195, 1.547042870496), (82.131415982723, 1.765661416482, 66.486107404705, 1.540916132431), (83.17769237595, 1.775415217214, 67.532383797933, 1.549428403674), (200.55717355848, 2.869672983902, 184.911864980463, 2.50440166751), (144.275553475717, 2.344993548647, 128.630244897699, 2.046506966639), (66.731415982723, 1.622096549461, 51.086107404705, 1.415625169182), (66.731415982723, 1.622096549461, 51.086107404705, 1.415625169182), (106.674312918656, 1.994459970698, 91.029004340638, 1.740591664771), (98.764746985081, 1.920723880994, 83.119438407063, 1.676241201479), (89.051457875514, 1.830172773243, 73.406149297496, 1.597216048955), (76.208520857169, 1.710445854724, 60.563212279151, 1.492728779476), (-81.114733810244, 0.243816495264, -96.760042388261, 0.212781888644), (-100.81228135932, 0.060188196918, -116.457589937338, 0.0525270376), (-107.027636942068, 0.002246203559, -122.672945520086, 0.001960291633)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.083605812658, 0.083605812658, 10.144851657941, 390.268292682927, 10.144851657941), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.173345881531, 0.256951694189, 8.799956740986, 256.142857142857, 8.799956740986), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.130940145755, 0.387891839944, 8.685696335079, 326.52, 8.685696335079), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.109618125644, 0.497509965588, 7.574307987214, 248.333333333333, 7.574307987214), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.052918992645, 0.550428958234, 6.581799710252, 358.625, 6.581799710252), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.036047200809, 0.586476159043, 5.97782746752, 442.8, 5.97782746752), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.053146656898, 0.639622815941, 6.295348049275, 340.666666666667, 6.295348049275), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.032748676483, 0.672371492424, 6.7885277293, 178.333333333333, 6.7885277293), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.010351232603, 0.682722725027, 5.721931355439, 101.0, 5.721931355439), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.064255907227, 0.746978632254, 6.393462769052, 271.6, 6.393462769052), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.253021367746, 1.0, 5.311313521255, 40.083333333333, 5.311313521255)], [('Check', 33, 0.045961002786, 4.443445914465, (33, 24, 147.899331006399, 0.029674825643), 0.14155814241, 0.030277641617, 6.951185495119, 0.009681316846, 1.001394700139, 6.748264499571, 0.003180697065, 0.009681316846, 7.124087591241, 0.182583412968, 1.026303148176, 6.788085771794, 0.043001969288, 0.182583412968), ('FAIL', 19, 0.026462395543, 5.239912520379, (18, 7, 106.392452006981, 0.021346800162), 0.096112230094, 0.020557289099, 6.940027894003, -0.00147628427, 0.999787325019, 6.747130562041, 0.002046759535, -0.00147628427, 6.992846924177, 0.051342745904, 1.00739648707, 6.747305510425, 0.002221707919, 0.051342745904), ('Optional', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('PASS', 13, 0.018105849582, 5.787400315682, (13, 4, 80.016761198371, 0.016054727367), 0.072631981547, 0.015535136798, 6.940027894003, -0.00147628427, 0.999787325019, 6.746341431773, 0.001257629266, -0.00147628427, 6.910638297872, -0.030865880401, 0.995553430552, 6.736382627783, -0.008701174723, -0.030865880401), ('Path', 12, 0.016713091922, 5.902877533102, (12, 1, 82.379581151832, 0.016528808417), 0.068382667174, 0.014626257835, 6.951185495119, 0.009681316846, 1.001394700139, 6.746173559913, 0.001089757407, 0.009681316846, 6.934844192635, -0.006659985638, 0.999040555841, 6.735083262681, -0.010000539825, -0.006659985638), ('WARN', 14, 0.019498607242, 5.680485111765, (14, 5, 81.838488947062, 0.016420242566), 0.076774054808, 0.016421078134, 6.940027894003, -0.00147628427, 0.999787325019, 6.746496363775, 0.001412561269, -0.00147628427, 6.965909090909, 0.024404912636, 1.003515796002, 6.737846384011, -0.007237418495, 0.024404912636), ('action', 4, 0.005571030641, 7.487840033823, (2, 3, 13.870586655927, 0.002783023005), 0.028914625114, 0.006184502296, 6.962343096234, 0.020838917961, 1.00300207526, 6.74377371374, -0.001310088766, 0.020838917961, 6.96918767507, 0.027683496797, 1.003988112099, 6.732862933377, -0.012220869129, 0.027683496797), ('add_argument', 5, 0.006963788301, 7.165911938936, (3, 3, 22.015438313868, 0.004417222776), 0.03458935694, 0.007398261487, 6.940027894003, -0.00147628427, 0.999787325019, 6.74428212096, -0.000801681546, -0.00147628427, 6.95652173913, 0.015017560857, 1.002163444762, 6.732050926176, -0.01303287633, 0.015017560857), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (4, 1, 31.26352530541, 0.006272777951), 0.028914625114, 0.006184502296, 6.951185495119, 0.009681316846, 1.001394700139, 6.74377371374, -0.001310088766, 0.009681316846, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('append', 22, 0.030640668524, 5.028408415186, (22, 18, 92.033420593368, 0.018465774597), 0.106795816915, 0.022842384166, 6.962343096234, 0.020838917961, 1.00300207526, 6.747433012532, 0.002349210026, 0.020838917961, 7.091954022989, 0.150449844716, 1.021673954355, 6.754449992292, 0.009366189786, 0.150449844716), ('arg', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('args', 7, 0.009749303621, 6.680485111765, (7, 0, 57.013961605585, 0.011439398396), 0.045144729721, 0.009655933062, 6.940027894003, -0.00147628427, 0.999787325019, 6.745024197634, -5.9604872e-05, -0.00147628427, 6.931082981716, -0.010421196557, 0.998498712053, 6.731585511038, -0.013498291468, -0.010421196557), ('argv', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('attrib', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('b', 7, 0.009749303621, 6.680485111765, (6, 5, 31.958696916812, 0.006412258611), 0.045144729721, 0.009655933062, 6.951185495119, 0.009681316846, 1.001394700139, 6.745024197634, -5.9604872e-05, 0.009681316846, 6.987341772152, 0.045837593879, 1.006603409391, 6.731585511038, -0.013498291468, 0.045837593879), ('base', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('bool', 4, 0.005571030641, 7.487840033823, (4, 1, 31.26352530541, 0.006272777951), 0.028914625114, 0.006184502296, 6.962343096234, 0.020838917961, 1.00300207526, 6.74377371374, -0.001310088766, 0.020838917961, 6.946778711485, 0.005274533212, 1.000759854504, 6.732862933377, -0.012220869129, 0.005274533212), ('c', 6, 0.008356545961, 6.902877533102, (5, 2, 35.097513089005, 0.007042037137), 0.039983649859, 0.008552038056, 6.97350069735, 0.031996519077, 1.004609450381, 6.744687273059, -0.000396529447, 0.031996519077, 6.943820224719, 0.002316046446, 1.000333651956, 6.731647477201, -0.013436325305, 0.002316046446), ('cand', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('candidates', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.901960784314, -0.039543393959, 0.994303339313, 6.732862933377, -0.012220869129, -0.039543393959), ('check', 10, 0.013927576602, 6.165911938936, (10, 1, 68.351948807446, 0.013714275443), 0.059524853427, 0.012731674411, 6.951185495119, 0.009681316846, 1.001394700139, 6.745788837085, 0.000705034578, 0.009681316846, 6.960451977401, 0.018947799128, 1.002729638799, 6.733029712319, -0.012054090187, 0.018947799128), ('checks', 43, 0.059888579387, 4.061575279121, (41, 28, 191.195789703316, 0.038361916072), 0.168602488154, 0.03606211289, 6.962343096234, 0.020838917961, 1.00300207526, 6.748804313737, 0.003720511231, 0.020838917961, 7.17037037037, 0.228866192097, 1.032970691398, 6.826936892481, 0.081853089975, 0.228866192097), ('colour', 7, 0.009749303621, 6.680485111765, (7, 1, 53.584060500291, 0.010751215991), 0.045144729721, 0.009655933062, 6.940027894003, -0.00147628427, 0.999787325019, 6.745024197634, -5.9604872e-05, -0.00147628427, 6.942334739803, 0.00083056153, 1.000119651521, 6.731585511038, -0.013498291468, 0.00083056153), ('counts', 10, 0.013927576602, 6.165911938936, (9, 2, 59.676919720768, 0.011973699783), 0.059524853427, 0.012731674411, 6.951185495119, 0.009681316846, 1.001394700139, 6.745788837085, 0.000705034578, 0.009681316846, 6.937853107345, -0.003651070928, 0.999474023089, 6.733029712319, -0.012054090187, -0.003651070928), ('detail', 10, 0.013927576602, 6.165911938936, (10, 0, 71.448516579407, 0.014335577163), 0.059524853427, 0.012731674411, 6.951185495119, 0.009681316846, 1.001394700139, 6.745788837085, 0.000705034578, 0.009681316846, 6.915254237288, -0.026249940985, 0.996218407378, 6.733029712319, -0.012054090187, -0.026249940985), ('diffuse', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('exc', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.924369747899, -0.017134430374, 0.997531596908, 6.732862933377, -0.012220869129, -0.017134430374), ('expected', 5, 0.006963788301, 7.165911938936, (5, 1, 36.29435718441, 0.007282174395), 0.03458935694, 0.007398261487, 6.940027894003, -0.00147628427, 0.999787325019, 6.74428212096, -0.000801681546, -0.00147628427, 6.92286115007, -0.018643028203, 0.997314266804, 6.732050926176, -0.01303287633, -0.018643028203), ('failed', 5, 0.006963788301, 7.165911938936, (5, 1, 33.838459860384, 0.00678941811), 0.03458935694, 0.007398261487, 6.97350069735, 0.031996519077, 1.004609450381, 6.74428212096, -0.000801681546, 0.031996519077, 6.945301542777, 0.003797364504, 1.00054705211, 6.732050926176, -0.01303287633, 0.003797364504), ('found', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('g', 6, 0.008356545961, 6.902877533102, (5, 5, 23.813845258871, 0.00477805884), 0.039983649859, 0.008552038056, 6.97350069735, 0.031996519077, 1.004609450381, 6.744687273059, -0.000396529447, 0.031996519077, 6.977528089888, 0.036023911615, 1.005189640558, 6.731647477201, -0.013436325305, 0.036023911615), ('get', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.924369747899, -0.017134430374, 0.997531596908, 6.732862933377, -0.012220869129, -0.017134430374), ('group', 13, 0.018105849582, 5.787400315682, (13, 2, 83.451308900524, 0.016743842075), 0.072631981547, 0.015535136798, 6.951185495119, 0.009681316846, 1.001394700139, 6.746341431773, 0.001257629266, 0.009681316846, 6.944680851064, 0.003176672791, 1.000457634644, 6.736382627783, -0.008701174723, 0.003176672791), ('help', 5, 0.006963788301, 7.165911938936, (2, 4, 15.112498321922, 0.003032202713), 0.03458935694, 0.007398261487, 6.962343096234, 0.020838917961, 1.00300207526, 6.74428212096, -0.000801681546, 0.020838917961, 6.967741935484, 0.026237757211, 1.003779837415, 6.732050926176, -0.01303287633, 0.026237757211), ('hint', 5, 0.006963788301, 7.165911938936, (5, 0, 40.724258289703, 0.008170998854), 0.03458935694, 0.007398261487, 6.940027894003, -0.00147628427, 0.999787325019, 6.74428212096, -0.000801681546, -0.00147628427, 6.934081346424, -0.007422831849, 0.998930659457, 6.732050926176, -0.01303287633, -0.007422831849), ('is_file', 10, 0.013927576602, 6.165911938936, (10, 2, 65.369400814427, 0.013115850886), 0.059524853427, 0.012731674411, 6.951185495119, 0.009681316846, 1.001394700139, 6.745788837085, 0.000705034578, 0.009681316846, 6.960451977401, 0.018947799128, 1.002729638799, 6.733029712319, -0.012054090187, 0.018947799128), ('join', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('len', 4, 0.005571030641, 7.487840033823, (4, 1, 31.149505526469, 0.006249900788), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.946778711485, 0.005274533212, 1.000759854504, 6.732862933377, -0.012220869129, 0.005274533212), ('line', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.914685314685, -0.026818863588, 0.996136447822, 6.734185324556, -0.01089847795, -0.026818863588), ('lines', 6, 0.008356545961, 6.902877533102, (6, 1, 44.772542175684, 0.008983254851), 0.039983649859, 0.008552038056, 6.940027894003, -0.00147628427, 0.999787325019, 6.744687273059, -0.000396529447, -0.00147628427, 6.943820224719, 0.002316046446, 1.000333651956, 6.731647477201, -0.013436325305, 0.002316046446), ('link', 7, 0.009749303621, 6.680485111765, (7, 1, 53.584060500291, 0.010751215991), 0.045144729721, 0.009655933062, 6.940027894003, -0.00147628427, 0.999787325019, 6.745024197634, -5.9604872e-05, -0.00147628427, 6.942334739803, 0.00083056153, 1.000119651521, 6.731585511038, -0.013498291468, 0.00083056153), ('list', 12, 0.016713091922, 5.902877533102, (12, 7, 67.961314717859, 0.013635897817), 0.068382667174, 0.014626257835, 6.940027894003, -0.00147628427, 0.999787325019, 6.746173559913, 0.001089757407, -0.00147628427, 6.980169971671, 0.038665793398, 1.005570232677, 6.735083262681, -0.010000539825, 0.038665793398), ('m', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('matched', 6, 0.008356545961, 6.902877533102, (6, 1, 44.43920884235, 0.008916374166), 0.039983649859, 0.008552038056, 6.940027894003, -0.00147628427, 0.999787325019, 6.744687273059, -0.000396529447, -0.00147628427, 6.943820224719, 0.002316046446, 1.000333651956, 6.731647477201, -0.013436325305, 0.002316046446), ('minimum', 3, 0.004178272981, 7.902877533102, (3, 1, 20.718673647469, 0.004157037249), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('missing', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('model', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.914685314685, -0.026818863588, 0.996136447822, 6.734185324556, -0.01089847795, -0.026818863588), ('name', 12, 0.016713091922, 5.902877533102, (12, 2, 78.949680046539, 0.015840626013), 0.068382667174, 0.014626257835, 6.951185495119, 0.009681316846, 1.001394700139, 6.746173559913, 0.001089757407, 0.009681316846, 6.923512747875, -0.017991430398, 0.997408136632, 6.735083262681, -0.010000539825, -0.017991430398), ('ok', 5, 0.006963788301, 7.165911938936, (5, 0, 40.724258289703, 0.008170998854), 0.03458935694, 0.007398261487, 6.940027894003, -0.00147628427, 0.999787325019, 6.74428212096, -0.000801681546, -0.00147628427, 6.92286115007, -0.018643028203, 0.997314266804, 6.732050926176, -0.01303287633, -0.018643028203), ('os', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('p', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('parser', 7, 0.009749303621, 6.680485111765, (5, 3, 36.305141629749, 0.007284338208), 0.045144729721, 0.009655933062, 6.940027894003, -0.00147628427, 0.999787325019, 6.745024197634, -5.9604872e-05, -0.00147628427, 6.964838255977, 0.023334077705, 1.003361530456, 6.731585511038, -0.013498291468, 0.023334077705), ('path', 10, 0.013927576602, 6.165911938936, (9, 5, 54.826352530541, 0.011000472017), 0.059524853427, 0.012731674411, 6.951185495119, 0.009681316846, 1.001394700139, 6.745788837085, 0.000705034578, 0.009681316846, 6.983050847458, 0.041546669185, 1.005985254509, 6.733029712319, -0.012054090187, 0.041546669185), ('plugin', 4, 0.005571030641, 7.487840033823, (4, 1, 29.792030250145, 0.005977534159), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('print', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('proc', 8, 0.011142061281, 6.487840033823, (8, 1, 54.728912158232, 0.01098092138), 0.050106161865, 0.01071712574, 6.962343096234, 0.020838917961, 1.00300207526, 6.745312630125, 0.000228827618, 0.020838917961, 6.952112676056, 0.010608497783, 1.001528270748, 6.731817504412, -0.013266298094, 0.010608497783), ('r', 7, 0.009749303621, 6.680485111765, (6, 5, 31.958696916812, 0.006412258611), 0.045144729721, 0.009655933062, 6.97350069735, 0.031996519077, 1.004609450381, 6.745024197634, -5.9604872e-05, 0.031996519077, 6.976090014065, 0.034585835792, 1.004982469923, 6.731585511038, -0.013498291468, 0.034585835792), ('readme', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('rel', 9, 0.012534818942, 6.317915032381, (9, 4, 51.497382198953, 0.01033254057), 0.054893043072, 0.011740984002, 6.940027894003, -0.00147628427, 0.999787325019, 6.745564805114, 0.000481002608, -0.00147628427, 6.96191819464, 0.020414016367, 1.002940863514, 6.732308038576, -0.01277576393, 0.020414016367), ('returncode', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('rgb', 8, 0.011142061281, 6.487840033823, (8, 1, 52.80017452007, 0.010593935498), 0.050106161865, 0.01071712574, 6.940027894003, -0.00147628427, 0.999787325019, 6.745312630125, 0.000228827618, -0.00147628427, 6.940845070423, -0.00065910785, 0.999905048267, 6.731817504412, -0.013266298094, -0.00065910785), ('root', 23, 0.032033426184, 4.964278077766, (23, 5, 133.700698080279, 0.026825982761), 0.110226229975, 0.023576109655, 6.951185495119, 0.009681316846, 1.001394700139, 6.74752450437, 0.002440701863, 0.009681316846, 6.987050359712, 0.045546181439, 1.006561428225, 6.757046075386, 0.01196227288, 0.045546181439), ('run', 4, 0.005571030641, 7.487840033823, (4, 2, 28.386271087842, 0.005695479753), 0.028914625114, 0.006184502296, 6.951185495119, 0.009681316846, 1.001394700139, 6.74377371374, -0.001310088766, 0.009681316846, 6.946778711485, 0.005274533212, 1.000759854504, 6.732862933377, -0.012220869129, 0.005274533212), ('s', 6, 0.008356545961, 6.902877533102, (4, 3, 31.211714659686, 0.006262382556), 0.039983649859, 0.008552038056, 6.962343096234, 0.020838917961, 1.00300207526, 6.744687273059, -0.000396529447, 0.020838917961, 6.955056179775, 0.013552001502, 1.001952314823, 6.731647477201, -0.013436325305, 0.013552001502), ('shutil', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('spec', 4, 0.005571030641, 7.487840033823, (4, 0, 32.579406631763, 0.006536799083), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.924369747899, -0.017134430374, 0.997531596908, 6.732862933377, -0.012220869129, -0.017134430374), ('st_size', 3, 0.004178272981, 7.902877533102, (3, 1, 20.647178592205, 0.004142692334), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('stat', 3, 0.004178272981, 7.902877533102, (3, 1, 20.647178592205, 0.004142692334), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('status', 5, 0.006963788301, 7.165911938936, (5, 1, 33.838459860384, 0.00678941811), 0.03458935694, 0.007398261487, 6.940027894003, -0.00147628427, 0.999787325019, 6.74428212096, -0.000801681546, -0.00147628427, 6.934081346424, -0.007422831849, 0.998930659457, 6.732050926176, -0.01303287633, -0.007422831849), ('str', 21, 0.029247910864, 5.095522611044, (18, 5, 112.962478184991, 0.022665023713), 0.103302074872, 0.022095113344, 6.951185495119, 0.009681316846, 1.001394700139, 6.747337160717, 0.002253358211, 0.009681316846, 7.00143472023, 0.059930541957, 1.008633653516, 6.751958449588, 0.006874647082, 0.059930541957), ('strict', 4, 0.005571030641, 7.487840033823, (4, 1, 28.693608202443, 0.005757144503), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('subprocess', 4, 0.005571030641, 7.487840033823, (4, 2, 28.052937754508, 0.005628599068), 0.028914625114, 0.006184502296, 6.951185495119, 0.009681316846, 1.001394700139, 6.74377371374, -0.001310088766, 0.009681316846, 6.957983193277, 0.016479015004, 1.002373983301, 6.732862933377, -0.012220869129, 0.016479015004), ('tail', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('text', 5, 0.006963788301, 7.165911938936, (5, 0, 40.724258289703, 0.008170998854), 0.03458935694, 0.007398261487, 6.940027894003, -0.00147628427, 0.999787325019, 6.74428212096, -0.000801681546, -0.00147628427, 6.92286115007, -0.018643028203, 0.997314266804, 6.732050926176, -0.01303287633, -0.018643028203), ('tool', 4, 0.005571030641, 7.487840033823, (4, 1, 29.66352530541, 0.005951750663), 0.028914625114, 0.006184502296, 6.940027894003, -0.00147628427, 0.999787325019, 6.74377371374, -0.001310088766, -0.00147628427, 6.935574229692, -0.005929948581, 0.999145725706, 6.732862933377, -0.012220869129, -0.005929948581), ('tuple', 3, 0.004178272981, 7.902877533102, (3, 2, 16.288539848749, 0.003268166101), 0.022887983066, 0.004895473597, 6.962343096234, 0.020838917961, 1.00300207526, 6.74308999687, -0.001993805636, 0.020838917961, 6.948251748252, 0.006747569979, 1.000972061646, 6.734185324556, -0.01089847795, 0.006747569979), ('validator', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('visual', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('visuals', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('w', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.937062937063, -0.00444124121, 0.999360190371, 6.734185324556, -0.01089847795, -0.00444124121), ('which', 3, 0.004178272981, 7.902877533102, (3, 0, 27.434554973822, 0.005504525476), 0.022887983066, 0.004895473597, 6.940027894003, -0.00147628427, 0.999787325019, 6.74308999687, -0.001993805636, -0.00147628427, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399), ('world', 8, 0.011142061281, 6.487840033823, (8, 1, 55.395578824898, 0.01111468275), 0.050106161865, 0.01071712574, 6.951185495119, 0.009681316846, 1.001394700139, 6.745312630125, 0.000228827618, 0.009681316846, 6.940845070423, -0.00065910785, 0.999905048267, 6.731817504412, -0.013266298094, -0.00065910785), ('wrong', 3, 0.004178272981, 7.902877533102, (3, 0, 24.434554973822, 0.004902599313), 0.022887983066, 0.004895473597, 6.951185495119, 0.009681316846, 1.001394700139, 6.74308999687, -0.001993805636, 0.009681316846, 6.925874125874, -0.015630052399, 0.997748319097, 6.734185324556, -0.01089847795, -0.015630052399)], (83, (0.006883140567, -0.00444124121, -0.039543393959, 0.228866192097), (0.00457301754, -0.00147628427, -0.00147628427, 0.031996519077)), ((0, 25, 25, 11, 19, 3), ([], ['Optional', 'PASS', 'arg', 'args', 'argv', 'candidates', 'detail', 'exc', 'expected', 'found', 'get', 'line', 'm', 'model', 'name', 'ok', 'os', 'print', 'readme', 'shutil', 'spec', 'tail', 'text', 'which', 'wrong'], ['Path', 'allow_unbuilt', 'attrib', 'base', 'cand', 'counts', 'diffuse', 'hint', 'join', 'minimum', 'missing', 'p', 'plugin', 'returncode', 'rgb', 'st_size', 'stat', 'status', 'strict', 'tool', 'validator', 'visual', 'visuals', 'w', 'world'], ['bool', 'c', 'colour', 'failed', 'group', 'len', 'lines', 'link', 'matched', 'run', 'tuple'], ['FAIL', 'WARN', 'action', 'add_argument', 'b', 'check', 'g', 'help', 'is_file', 'list', 'parser', 'path', 'proc', 'r', 'rel', 'root', 's', 'str', 'subprocess'], ['Check', 'append', 'checks']), [('checks', 43, 4.061575279121, 191.195789703316, 0.228866192097, 0.020838917961), ('Check', 33, 4.443445914465, 147.899331006399, 0.182583412968, 0.009681316846), ('root', 23, 4.964278077766, 133.700698080279, 0.045546181439, 0.009681316846), ('append', 22, 5.028408415186, 92.033420593368, 0.150449844716, 0.020838917961), ('str', 21, 5.095522611044, 112.962478184991, 0.059930541957, 0.009681316846), ('FAIL', 19, 5.239912520379, 106.392452006981, 0.051342745904, -0.00147628427), ('WARN', 14, 5.680485111765, 81.838488947062, 0.024404912636, -0.00147628427), ('PASS', 13, 5.787400315682, 80.016761198371, -0.030865880401, -0.00147628427), ('group', 13, 5.787400315682, 83.451308900524, 0.003176672791, 0.009681316846), ('Path', 12, 5.902877533102, 82.379581151832, -0.006659985638, 0.009681316846)], [('Optional', 3, 7.902877533102, 27.434554973822, -0.015630052399, -0.00147628427), ('arg', 3, 7.902877533102, 27.434554973822, -0.015630052399, -0.00147628427), ('argv', 3, 7.902877533102, 27.434554973822, -0.015630052399, -0.00147628427), ('attrib', 3, 7.902877533102, 27.434554973822, -0.00444124121, -0.00147628427), ('base', 3, 7.902877533102, 27.434554973822, -0.00444124121, -0.00147628427), ('found', 3, 7.902877533102, 27.434554973822, -0.015630052399, -0.00147628427), ('join', 3, 7.902877533102, 27.434554973822, -0.00444124121, -0.00147628427), ('line', 3, 7.902877533102, 27.434554973822, -0.026818863588, -0.00147628427), ('m', 3, 7.902877533102, 27.434554973822, -0.015630052399, -0.00147628427), ('minimum', 3, 7.902877533102, 20.718673647469, -0.00444124121, -0.00147628427)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-zlib inventory")
 if any("identifier-zlib" in t for t in md_texts): p.append("md identifier-zlib anchor divergence")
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
  self.assertTrue(problems(src,["identifier-zlib"]))
if __name__=="__main__": unittest.main()
