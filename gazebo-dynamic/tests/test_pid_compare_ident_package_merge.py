import ast,collections,math,os,unittest
# Distinct case-sensitively; length-limited Huffman package-merge profile.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 1, 10, 3156, 6.700636942675, 0.020097826646, 1.003008413887, 0.997000609521, 1.0, 0.0, 5, 9, 7.714285714286, 8.0, 1.183790751872, 6.700636942675, 1.219785412297, 0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0, 9, 0.0, 0.0, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21, 6.743099787686, 393, 6.711252653928, 3149, 6.791932059448, 28), [(0.0, 1.0, 0.0), (-160, 0.951749095296, 160), (-612, 0.837579617834, 612), (-612, 0.837579617834, 612), (9.466076350301, 1.003008413887, -9.466076350301), (7.466076350301, 1.002371286615, -7.466076350301), (-43, 0.986558299469, 43), (-5, 0.998418222082, 5), (-20, 0.993702770781, 20), (-949.6363548885, 0.768699350648, 949.6363548885), (-308, 0.911085450346, 308), (-36.518211747416, 0.988561314509, 36.518211747416), (-89.925396071445, 0.972295914077, 89.925396071445), (200.866962991302, 1.067972223408, -200.866962991302), (-1093, 0.74276300306, 1093)], ((6.700636942675, 7.0, 1.219785412297, 5, 9), [(5, 5, 0.034013605442, 81, 0.171974522293), (6, 21, 0.142857142857, 147, 0.312101910828), (7, 37, 0.251700680272, 127, 0.269639065817), (8, 32, 0.21768707483, 64, 0.135881104034), (9, 52, 0.353741496599, 52, 0.110403397028)], [('r', 18, 0.03821656051, 5, '00010', 90, 0.028517110266), ('rows', 18, 0.03821656051, 5, '00011', 90, 0.028517110266), ('x', 18, 0.03821656051, 5, '00100', 90, 0.028517110266), ('_', 15, 0.031847133758, 5, '00000', 75, 0.023764258555), ('p', 12, 0.025477707006, 5, '00001', 60, 0.019011406844), ('axes', 9, 0.019108280255, 6, '001100', 54, 0.01711026616), ('col', 9, 0.019108280255, 6, '001101', 54, 0.01711026616), ('path', 9, 0.019108280255, 6, '010111', 54, 0.01711026616), ('t', 9, 0.019108280255, 6, '011101', 54, 0.01711026616), ('ki', 8, 0.016985138004, 6, '010001', 48, 0.015209125475)], [('ArgumentParser', 1, 0.002123142251, 9, '111001100', 9, 0.002851711027), ('DictReader', 1, 0.002123142251, 9, '111001101', 9, 0.002851711027), ('FeedforwardParams', 1, 0.002123142251, 9, '111001110', 9, 0.002851711027), ('TorqueController', 1, 0.002123142251, 9, '111001111', 9, 0.002851711027), ('__file__', 1, 0.002123142251, 9, '111010000', 9, 0.002851711027), ('__name__', 1, 0.002123142251, 9, '111010001', 9, 0.002851711027), ('action', 1, 0.002123142251, 9, '111010010', 9, 0.002851711027), ('alpha', 1, 0.002123142251, 9, '111010011', 9, 0.002851711027), ('append', 1, 0.002123142251, 9, '111010100', 9, 0.002851711027), ('argparse', 1, 0.002123142251, 9, '111010101', 9, 0.002851711027)], [(4, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (5, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (6, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (7, False, 0, 0.0, 0.0, 0.0, 0.0, 0), (8, True, 3180, 6.751592356688, 0.050955414013, 1.007604562738, 0.0, 86), (9, True, 3156, 6.700636942675, 0.0, 1.0, 0.0, 52), (10, True, 3156, 6.700636942675, 0.0, 1.0, 0.0, 0), (11, True, 3156, 6.700636942675, 0.0, 1.0, 0.0, 0), (12, True, 3156, 6.700636942675, 0.0, 1.0, 0.0, 0), (16, True, 3156, 6.700636942675, 0.0, 1.0, 0.0, 0)], True), [(1, 'insert', 1, 9, '111100011'), (2, 'path', 9, 6, '010111'), (3, 'sys', 1, 9, '111111010'), (4, 'dirname', 1, 9, '111011000'), (5, 'path', 9, 6, '010111'), (6, 'os', 5, 6, '010110'), (7, '__file__', 1, 9, '111010000'), (8, 'KP', 3, 7, '1000001'), (9, 'KD', 3, 7, '0111111'), (10, 'KI_PID', 3, 7, '1000000')], [(462, 'out_dir', 4, 7, '1010110'), (463, 'args', 6, 6, '001011'), (464, 'dpi', 1, 9, '111011001'), (465, 'print', 1, 9, '111110000'), (466, 'dumps', 1, 9, '111011011'), (467, 'json', 2, 8, '11010110'), (468, 'out', 3, 7, '1010101'), (469, 'indent', 2, 8, '11010010'), (470, '__name__', 1, 9, '111010001'), (471, 'main', 2, 8, '11011001')], (), (), [(1, 9, 9.0, 0.0, 0.0), (2, 15, 7.5, -1.5, 0.833333333333), (4, 33, 8.25, 0.75, 1.1), (8, 61, 7.625, -0.625, 0.924242424242), (16, 118, 7.375, -0.25, 0.967213114754), (32, 230, 7.1875, -0.1875, 0.974576271186), (64, 447, 6.984375, -0.203125, 0.971739130435), (128, 891, 6.9609375, -0.0234375, 0.996644295302), (256, 1682, 6.5703125, -0.390625, 0.943883277217), (471, 3156, 6.700636942675, 0.130324442675, 1.019835349182)], [(8, 6.751592356688, 0.050955414013, 1.007604562738, 0.0, 1), (8, 6.751592356688, 0.050955414013, 1.007604562738, 0.0, 1), (9, 6.700636942675, 0.0, 1.0, 0.0, 1), (11, 6.700636942675, 0.0, 1.0, 0.0, 1), (12, 6.700636942675, 0.0, 1.0, 0.0, 1), (16, 6.700636942675, 0.0, 1.0, 0.0, 1), (10, 6.700636942675, 0.0, 1.0, 0.0, 1), (10, 6.700636942675, 0.0, 1.0, 0.0, 1), (10, 6.700636942675, 0.0, 1.0, 0.0, 1), (10, 6.700636942675, 0.0, 1.0, 0.0, 1), (10, 6.072186836518, -0.628450106157, 0.906210392902, 0.0, 1), (10, 6.27446300716, -0.426173935515, 0.936397996316, 0.0, 1), (10, 6.072186836518, -0.628450106157, 0.906210392902, 0.0, 1), (10, 4.677282377919, -2.023354564756, 0.698035487959, 0.0, 1), (10, 6.273885350318, -0.426751592357, 0.936311787072, 0.0, 1), (10, 6.71974522293, 0.019108280255, 1.002851711027, 0.0, 1)], 0.589523980963135, [], [(6.709745762712, 0.009108820037, 1.001359396146, 10), (6.693617021277, -0.007019921399, 0.998952350133, 10)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.707808557561, 19.408121055678, 4.651885855096, 2182.720471583268, 4.673960606069, 272.406841960059, 6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.111392943419, 1.016674244621, 0.091295116773, 1.013624841572, 1.779199335263), (21.319460883971, 4.191278505176, 21.299363057325, 4.178707224335, 340.520408822375), (0.030713537899, 1.004597463972, 0.010615711253, 1.001584283904, 0.490565241709), (3142.319460883971, 471.369143314255, 3142.299363057325, 469.955323193916, 50190.00777243923), (0.062560671657, 1.009364614228, 0.042462845011, 1.006337135615, 0.999236594428), (386.319460883971, 58.827587590506, 386.299363057325, 58.651140684411, 6170.402782330915), (2.03631089435, 1.304812360048, 2.016213067704, 1.300898718279, 32.5245287396), (14.319460883971, 3.143458878882, 14.299363057325, 3.134030418251, 228.714445494814), (0.67402563981, 1.100893899145, 0.653927813163, 1.097591888466, 10.765726566626), (-5.761218521549, 0.137611737393, -5.781316348195, 0.137198986058, -92.019798106057), (0.097631184921, 1.014614267385, 0.077533358275, 1.011571043012, 1.559392668698), (0.211022234441, 1.031587605547, 0.190924407795, 1.028493471506, 3.370506315031), (-4.72300196104, 0.293020835743, -4.743099787686, 0.292141951838, -75.437112007429), (-0.406371309217, 0.939170880949, -0.426469135863, 0.936353940751, -6.490676527949), (-5.850030641453, 0.124317582781, -5.870128468099, 0.123944705807, -93.438330194769), (2.340692306476, 1.350374762549, 2.32059447983, 1.346324461343, 37.386194025569), (-1.401805974009, 0.790165741168, -1.421903800655, 0.787795725568, -22.390038188911), (0.020097826646, 1.003008413887, -0.0, 1.0, 0.321008124136), (-6.660441289383, 0.003008413887, -6.680539116029, 0.002999390479, -106.382436363733), (0.359800586731, 1.053858016618, 0.339702760085, 1.050697084918, 5.746835886469), (1.319460883971, 1.197508144336, 1.299363057325, 1.19391634981, 21.074799315058), (0.0, 1.0, -0.020097826646, 0.997000609521, 0.0), (0.004246284501, 1.000635620034, -0.015851542145, 0.997634323083, 0.067822847029), (0.511115333778, 1.076508096862, 0.491017507132, 1.073279228726, 8.163677466366), (-0.68696923549, 0.897168593199, -0.707067062136, 0.894477634263, -10.972465307198), (0.293366919456, 1.043913659416, 0.27326909281, 1.040782554725, 4.685738719751), (-0.194147930854, 0.97093828395, -0.2142457575, 0.968026060905, -3.100985205304), (0.184701840492, 1.027647744783, 0.164604013846, 1.024565427922, 2.950109600651), (0.094970887194, 1.014216051361, 0.074873060548, 1.011174021394, 1.516901647258), (0.0, 1.0, -0.020097826646, 0.997000609521, 0.0), (0.167156380737, 1.025021390914, 0.147058554091, 1.021946951514, 2.669868596382), (-0.528159700629, 0.920940557123, -0.548257527275, 0.918178296785, -8.435914874227), (0.369726898004, 1.055343871442, 0.349629071358, 1.052178483083, 5.905381714205), (-0.201175666464, 0.969886312621, -0.22127349311, 0.96697724485, -3.213234169575), (0.047923549253, 1.007173605067, 0.027825722607, 1.004152698146, 0.765448370049), (-0.054750609422, 0.991804462414, -0.074848436068, 0.988829653553, -0.874492089886), (-0.187221477956, 0.971975094419, -0.207319304602, 0.969059761576, -2.990353956927), (0.234595678216, 1.035116279411, 0.21449785157, 1.032011561499, 3.747027970772), (0.223602416104, 1.033470714297, 0.203504589458, 1.030370932077, 3.57144050498), (0.202547144894, 1.030318981953, 0.182449318248, 1.027228653008, 3.235139807732), (0.309166334236, 1.0462786504, 0.28906850759, 1.043140452178, 4.938091403963), (0.258236513792, 1.038655041054, 0.238138687146, 1.035539709013, 4.124626027272), (0.325021341142, 1.048651962888, 0.304923514496, 1.045506646175, 5.191332021197), (-6.61793064872, 0.009371768688, -6.638028475366, 0.009343659095, -105.703444487869), (0.32299278514, 1.048348311346, 0.302894958494, 1.045203905403, 5.158931355778), (-6.660801648883, 0.002954472207, -6.680899475529, 0.002945610591, -106.388192126743), (-5.257581542286, 0.21300041045, -5.277679368932, 0.212361539047, -83.975567015498), (-0.488853417947, 0.926824256328, -0.508951244593, 0.924044348478, -7.808103902784), (-6.625404273702, 0.00825305284, -6.645502100348, 0.008228298712, -105.822815322258)], [(86.674731810364, 1.844986645807, 85.235781642666, 1.819462790653), (84.606549992182, 1.824824068076, 83.167599824484, 1.799579145408), (105.071742243639, 2.024337972477, 103.632792075941, 1.996332940944), (161.065836104842, 2.570220960155, 159.626885937144, 2.53466409168), (116.089876458517, 2.131753087342, 114.650926290819, 2.102262057067), (74.424731810364, 1.725562146938, 72.985781642666, 1.70169043036), (74.424731810364, 1.725562146938, 72.985781642666, 1.70169043036), (96.314328413336, 1.938962482021, 94.875378245638, 1.912138549364), (116.297198720966, 2.133774259366, 114.858248553268, 2.104255267858), (69.24632439307, 1.675078170549, 67.807374225372, 1.65190485778), (62.66816856454, 1.610948132728, 61.229218396842, 1.588662005674), (-78.854168893791, 0.231255542535, -80.293119061489, 0.228056314516), (-95.80186572915, 0.066033485264, -97.240815896848, 0.065119966938), (-102.263166278808, 0.003042662392, -103.702116446506, 0.003000569689)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.148288973384, 0.148288973384, 9.0, 9.0, 9.0), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.162230671736, 0.31051964512, 8.0, 8.0, 8.0), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.153041825095, 0.463561470215, 7.0, 7.0, 7.0), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.106463878327, 0.570025348542, 7.0, 7.0, 7.0), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.041191381496, 0.611216730038, 6.5, 6.5, 6.5), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.091254752852, 0.70247148289, 6.0, 6.0, 6.0), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.039923954373, 0.742395437262, 6.0, 6.0, 6.0), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.060836501901, 0.803231939163, 6.0, 6.0, 6.0), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.068441064639, 0.871673003802, 6.0, 6.0, 6.0), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.871673003802, 0.0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.128326996198, 1.0, 5.0, 5.0, 5.0)], [('DT', 6, 0.012738853503, 6.294620748892, (6, '001010', 36, 0.011406844106), 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.001490716899, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, -0.012464899664), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (7, '0111110', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('KD', 3, 0.006369426752, 7.294620748892, (7, '0111111', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('KI_PID', 3, 0.006369426752, 7.294620748892, (7, '1000000', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('KP', 3, 0.006369426752, 7.294620748892, (7, '1000001', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('Q_START', 4, 0.008492569002, 6.879583249613, (7, '1000010', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (7, '1000011', 35, 0.011089987326), 0.04825286817, 0.010420442483, 6.7, -0.000636942675, 0.999904942966, 6.680474081792, -6.5034237e-05, -0.000636942675, 6.68669527897, -0.013941663705, 0.99791935247, 6.666460508509, -0.01407860752, -0.013941663705), ('T_END', 3, 0.006369426752, 7.294620748892, (7, '1000100', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('_', 15, 0.031847133758, 4.972692654004, (5, '00000', 75, 0.023764258555), 0.109770952004, 0.023705573059, 6.704255319149, 0.003618376474, 1.000540004854, 6.684071421262, 0.003532305233, 0.003618376474, 6.714912280702, 0.014275338027, 1.002130444934, 6.690025040516, 0.009485924487, 0.014275338027), ('abs', 3, 0.006369426752, 7.294620748892, (7, '1000101', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('ap', 4, 0.008492569002, 6.879583249613, (7, '1000110', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('args', 6, 0.012738853503, 6.294620748892, (6, '001011', 36, 0.011406844106), 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.001490716899, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, -0.012464899664), ('ax', 3, 0.006369426752, 7.294620748892, (7, '1000111', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('axes', 9, 0.019108280255, 5.70965824817, (6, '001100', 54, 0.01711026616), 0.075623570382, 0.016331279268, 6.702127659574, 0.001490716899, 1.00022247391, 6.682430857406, 0.001891741376, 0.001490716899, 6.692640692641, -0.007996250034, 0.998806643293, 6.671618171492, -0.008920944537, -0.007996250034), ('bench', 4, 0.008492569002, 6.879583249613, (7, '1001000', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('c', 3, 0.006369426752, 7.294620748892, (7, '1001001', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('col', 9, 0.019108280255, 5.70965824817, (6, '001101', 54, 0.01711026616), 0.075623570382, 0.016331279268, 6.702127659574, 0.001490716899, 1.00022247391, 6.682430857406, 0.001891741376, 0.001490716899, 6.692640692641, -0.007996250034, 0.998806643293, 6.671618171492, -0.008920944537, -0.007996250034), ('ctl', 5, 0.010615711253, 6.557655154725, (7, '1001010', 35, 0.011089987326), 0.04825286817, 0.010420442483, 6.7, -0.000636942675, 0.999904942966, 6.680474081792, -6.5034237e-05, -0.000636942675, 6.68669527897, -0.013941663705, 0.99791935247, 6.666460508509, -0.01407860752, -0.013941663705), ('default', 3, 0.006369426752, 7.294620748892, (7, '1001011', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('e', 7, 0.014861995754, 6.072228327555, (6, '001110', 42, 0.013307984791), 0.062553366486, 0.013508704919, 6.702127659574, 0.001490716899, 1.00022247391, 6.681606143442, 0.001067027413, 0.001490716899, 6.689655172414, -0.010981770261, 0.998361085617, 6.668113963956, -0.012425152073, -0.010981770261), ('err', 3, 0.006369426752, 7.294620748892, (7, '1001100', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('f', 6, 0.012738853503, 6.294620748892, (6, '001111', 36, 0.011406844106), 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.001490716899, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, -0.012464899664), ('fig', 4, 0.008492569002, 6.879583249613, (7, '1001101', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('float', 7, 0.014861995754, 6.072228327555, (6, '010000', 42, 0.013307984791), 0.062553366486, 0.013508704919, 6.702127659574, 0.001490716899, 1.00022247391, 6.681606143442, 0.001067027413, 0.001490716899, 6.689655172414, -0.010981770261, 0.998361085617, 6.668113963956, -0.012425152073, -0.010981770261), ('gazebo', 3, 0.006369426752, 7.294620748892, (7, '1001110', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('inertia', 4, 0.008492569002, 6.879583249613, (7, '1001111', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('join', 3, 0.006369426752, 7.294620748892, (7, '1010000', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('k', 4, 0.008492569002, 6.879583249613, (7, '1010001', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('key', 3, 0.006369426752, 7.294620748892, (7, '1010010', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('ki', 8, 0.016985138004, 5.879583249613, (6, '010001', 48, 0.015209125475), 0.069221512566, 0.014948723624, 6.702127659574, 0.001490716899, 1.00022247391, 6.682046156411, 0.001507040382, 0.001490716899, 6.691144708423, -0.009492234252, 0.998583383291, 6.669663659895, -0.010875456134, -0.009492234252), ('label', 4, 0.008492569002, 6.879583249613, (7, '1010011', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('len', 8, 0.016985138004, 5.879583249613, (6, '010010', 48, 0.015209125475), 0.069221512566, 0.014948723624, 6.702127659574, 0.001490716899, 1.00022247391, 6.682046156411, 0.001507040382, 0.001490716899, 6.691144708423, -0.009492234252, 0.998583383291, 6.669663659895, -0.010875456134, -0.009492234252), ('math', 6, 0.012738853503, 6.294620748892, (6, '010011', 36, 0.011406844106), 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.001490716899, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, -0.012464899664), ('max', 8, 0.016985138004, 5.879583249613, (6, '010100', 48, 0.015209125475), 0.069221512566, 0.014948723624, 6.702127659574, 0.001490716899, 1.00022247391, 6.682046156411, 0.001507040382, 0.001490716899, 6.691144708423, -0.009492234252, 0.998583383291, 6.669663659895, -0.010875456134, -0.009492234252), ('name', 6, 0.012738853503, 6.294620748892, (6, '010101', 36, 0.011406844106), 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.001490716899, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, -0.012464899664), ('open', 3, 0.006369426752, 7.294620748892, (7, '1010100', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('os', 5, 0.010615711253, 6.557655154725, (6, '010110', 30, 0.009505703422), 0.04825286817, 0.010420442483, 6.7, -0.000636942675, 0.999904942966, 6.680474081792, -6.5034237e-05, -0.000636942675, 6.68669527897, -0.013941663705, 0.99791935247, 6.666460508509, -0.01407860752, -0.013941663705), ('out', 3, 0.006369426752, 7.294620748892, (7, '1010101', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('out_dir', 4, 0.008492569002, 6.879583249613, (7, '1010110', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('p', 12, 0.025477707006, 5.294620748892, (5, '00001', 60, 0.019011406844), 0.093501947624, 0.020192202127, 6.704255319149, 0.003618376474, 1.000540004854, 6.683359532279, 0.00282041625, 0.003618376474, 6.703703703704, 0.003066761029, 1.000457682017, 6.679539369755, -0.000999746274, 0.003066761029), ('path', 9, 0.019108280255, 5.70965824817, (6, '010111', 54, 0.01711026616), 0.075623570382, 0.016331279268, 6.702127659574, 0.001490716899, 1.00022247391, 6.682430857406, 0.001891741376, 0.001490716899, 6.692640692641, -0.007996250034, 0.998806643293, 6.671618171492, -0.008920944537, -0.007996250034), ('payload', 6, 0.012738853503, 6.294620748892, (6, '011000', 36, 0.011406844106), 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.001490716899, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, -0.012464899664), ('payload_kg', 5, 0.010615711253, 6.557655154725, (6, '011001', 30, 0.009505703422), 0.04825286817, 0.010420442483, 6.7, -0.000636942675, 0.999904942966, 6.680474081792, -6.5034237e-05, -0.000636942675, 6.68669527897, -0.013941663705, 0.99791935247, 6.666460508509, -0.01407860752, -0.013941663705), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (7, '1010111', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('q', 6, 0.012738853503, 6.294620748892, (6, '011010', 36, 0.011406844106), 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.001490716899, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, -0.012464899664), ('qd', 6, 0.012738853503, 6.294620748892, (6, '011011', 36, 0.011406844106), 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.001490716899, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, -0.012464899664), ('qdes', 3, 0.006369426752, 7.294620748892, (7, '1011000', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('qq', 4, 0.008492569002, 6.879583249613, (7, '1011001', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('r', 18, 0.03821656051, 4.70965824817, (5, '00010', 90, 0.028517110266), 0.124757439597, 0.026941978229, 6.704255319149, 0.003618376474, 1.000540004854, 6.684648850409, 0.00410973438, 0.003618376474, 6.726269315673, 0.025632372998, 1.003825363651, 6.70263625353, 0.022097137501, 0.025632372998), ('rows', 18, 0.03821656051, 4.70965824817, (5, '00011', 90, 0.028517110266), 0.124757439597, 0.026941978229, 6.704255319149, 0.003618376474, 1.000540004854, 6.684648850409, 0.00410973438, 0.003618376474, 6.726269315673, 0.025632372998, 1.003825363651, 6.70263625353, 0.022097137501, 0.025632372998), ('run_step', 3, 0.006369426752, 7.294620748892, (7, '1011010', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('series', 3, 0.006369426752, 7.294620748892, (7, '1011011', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('sqrt', 3, 0.006369426752, 7.294620748892, (7, '1011100', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('ss', 3, 0.006369426752, 7.294620748892, (7, '1011101', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('stats', 4, 0.008492569002, 6.879583249613, (7, '1011110', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('sum', 7, 0.014861995754, 6.072228327555, (6, '011100', 42, 0.013307984791), 0.062553366486, 0.013508704919, 6.702127659574, 0.001490716899, 1.00022247391, 6.681606143442, 0.001067027413, 0.001490716899, 6.689655172414, -0.010981770261, 0.998361085617, 6.668113963956, -0.012425152073, -0.010981770261), ('t', 9, 0.019108280255, 5.70965824817, (6, '011101', 54, 0.01711026616), 0.075623570382, 0.016331279268, 6.702127659574, 0.001490716899, 1.00022247391, 6.682430857406, 0.001891741376, 0.001490716899, 6.692640692641, -0.007996250034, 0.998806643293, 6.671618171492, -0.008920944537, -0.007996250034), ('tau', 8, 0.016985138004, 5.879583249613, (6, '011110', 48, 0.015209125475), 0.069221512566, 0.014948723624, 6.702127659574, 0.001490716899, 1.00022247391, 6.682046156411, 0.001507040382, 0.001490716899, 6.691144708423, -0.009492234252, 0.998583383291, 6.669663659895, -0.010875456134, -0.009492234252), ('taus', 4, 0.008492569002, 6.879583249613, (7, '1011111', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('tip', 3, 0.006369426752, 7.294620748892, (7, '1100000', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('track', 4, 0.008492569002, 6.879583249613, (7, '1100001', 28, 0.008871989861), 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, -0.000636942675, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, -0.013270775652), ('w', 3, 0.006369426752, 7.294620748892, (7, '1100010', 21, 0.006653992395), 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, -0.000636942675, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, -0.012602754641), ('x', 18, 0.03821656051, 4.70965824817, (5, '00100', 90, 0.028517110266), 0.124757439597, 0.026941978229, 6.704255319149, 0.003618376474, 1.000540004854, 6.684648850409, 0.00410973438, 0.003618376474, 6.726269315673, 0.025632372998, 1.003825363651, 6.70263625353, 0.022097137501, 0.025632372998)], (63, (-0.009734262644, -0.012602754641, -0.013941663705, 0.025632372998), (0.000342456177, -0.000636942675, -0.000636942675, 0.003618376474)), ((0, 50, 8, 1, 4, 0), ([], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'abs', 'ap', 'args', 'ax', 'bench', 'c', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'label', 'math', 'name', 'open', 'os', 'out', 'out_dir', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 'taus', 'tip', 'track', 'w'], ['axes', 'col', 'ki', 'len', 'max', 'path', 't', 'tau'], ['p'], ['_', 'r', 'rows', 'x'], []), [('r', 18, 4.70965824817, 5, 0.025632372998, 0.003618376474), ('rows', 18, 4.70965824817, 5, 0.025632372998, 0.003618376474), ('x', 18, 4.70965824817, 5, 0.025632372998, 0.003618376474), ('_', 15, 4.972692654004, 5, 0.014275338027, 0.003618376474), ('p', 12, 5.294620748892, 5, 0.003066761029, 0.003618376474), ('axes', 9, 5.70965824817, 6, -0.007996250034, 0.001490716899), ('col', 9, 5.70965824817, 6, -0.007996250034, 0.001490716899), ('path', 9, 5.70965824817, 6, -0.007996250034, 0.001490716899), ('t', 9, 5.70965824817, 6, -0.007996250034, 0.001490716899), ('ki', 8, 5.879583249613, 6, -0.009492234252, 0.001490716899)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('KD', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('KI_PID', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('KP', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('T_END', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('abs', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('ax', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('c', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('default', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675), ('err', 3, 7.294620748892, 7, -0.012602754641, -0.000636942675)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-package-merge inventory")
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
