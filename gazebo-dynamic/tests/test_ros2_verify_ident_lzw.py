import ast,collections,math,os,unittest
# Distinct case-sensitively; LZW dictionary-coding parse profile.
# Prefix rule: emission crossing k counted in first prefix >= its end position.
# Reset variant: continue current w only if one-symbol phrase, else reset w to its last symbol.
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
    if ell_next>ell+1:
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
 Blz0,lz_emissions,lz_additions,lz_next,lzdec_ok,lz_kwk,lz_dec_next=lzw(x)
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
 alloc=[0.0]*N
 for start,code,phrase,wd,nc in lz_emissions:
  for j in range(start,start+len(phrase)): alloc[j]=wd/len(phrase)
 ideal=alloc
 alloc_sym=collections.Counter()
 for j in range(N): alloc_sym[x[j]]+=alloc[j]
 first_pos={}
 for i,t in enumerate(x): first_pos.setdefault(t,i+1)
 emit_contains=collections.Counter()
 multi_cov=collections.Counter()
 for start,code,phrase,wd,nc in lz_emissions:
  for t in set(phrase): emit_contains[t]+=1
  if len(phrase)>1:
   for t in phrase: multi_cov[t]+=1
 lit_only=N*(1+fixed)
 single=sum(1 for e in lz_emissions if len(e[2])==1)
 reused=len(lz_emissions)-single
 maxlen=max((len(e[2]) for e in lz_emissions),default=0)
 first_max=next((e for e in lz_emissions if len(e[2])==maxlen),None)
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  len(lz_emissions),len(lz_additions),lz_next,
  single,single/len(lz_emissions) if lz_emissions else 0.0,
  reused,reused/len(lz_emissions) if lz_emissions else 0.0,
  maxlen,(first_max[0]+1) if first_max else 0,first_max[1] if first_max else 0,
  lz_kwk,lz_dec_next,
  N*fixed,N*fixed-Blz0,lit_only,lit_only-Blz0,8*N,8*N-Blz0,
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
  Bah0/N if N else 0.0,Blz770/N if N else 0.0))
 totals=(Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
 comp_rows=[tuple(r12(v) for v in (Blz0-Tx,Blz0/Tx if Tx else 0.0,Tx-Blz0)) for Tx in totals]
 def dist_counts(vals):
  out=[]
  for l in sorted(set(vals)):
   c=sum(1 for v in vals if v==l)
   out.append((l,c,r12(c/len(vals)) if vals else 0.0))
  return out
 phrase_lens=[len(e[2]) for e in lz_emissions]
 covered_by_len=[(l,sum(len(e[2]) for e in lz_emissions if len(e[2])==l)) for l in sorted(set(phrase_lens))]
 dist=(dist_counts(phrase_lens),covered_by_len,
  stats(phrase_lens),stats([e[3] for e in lz_emissions]),
  stats([e[1] for e in lz_emissions]),
  dist_counts([len(a[1]) for a in lz_additions]),
  dist_counts([e[3] for e in lz_emissions]),
  first_max[2] if first_max else (),lzdec_ok)
 cum=0; tok_rows=[]
 for idx,(start,code,phrase,wd,nc) in enumerate(lz_emissions):
  cum+=wd
  tok_rows.append((idx+1,start+1,code,phrase,len(phrase),wd,cum,nc))
 cw_top=tok_rows[:10]; cw_bot=tok_rows[-10:]
 add_rows=[(a[0],a[1],len(a[1]),a[2]) for a in lz_additions]
 max_ids=tuple(add_rows[:10]); min_ids=tuple(add_rows[-10:])
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  inside=[e for e in lz_emissions if e[0]+len(e[2])<=k]
  cumk=sum(e[3] for e in inside)
  row=[k,len(inside),cumk,cumk/k if k else 0.0]
  row+=[cumk/k-prev,(cumk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cumk/k
 merges=pref
 def var_row(seq,**kw):
  out=lzw(seq,**kw)
  B2,emissions,additions,next_code,ok2,kwk,dnext=out
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,len(emissions),next_code,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 freq_order=sorted(freq,key=lambda v:(-freq[v],v))
 seen_o=[]; seen_s=set()
 for t in x:
  if t not in seen_s: seen_s.add(t); seen_o.append(t)
 fulls=[var_row(x,width_mode="fixed_final"),var_row(x,width_mode="fixed_initial"),
  var_row(x,width_mode="value"),
  var_row(x,cap=256),var_row(x,cap=512),var_row(x,cap=1024),var_row(x,cap=4096),
  var_row(x,cap=256,reset=True),var_row(x,cap=512,reset=True),
  var_row(x,cap=1024,reset=True),var_row(x,cap=4096,reset=True),
  var_row(x,order=freq_order),var_row(x,order=seen_o),
  var_row(x,offset=1),
  var_row(x,max_phrase=2),var_row(x,max_phrase=4),
  var_row(x,max_phrase=8),var_row(x,max_phrase=16),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Blz0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Blz0/(2*N) if N else 0.0))]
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
  out=lzw(seq2); B2=out[0]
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
 ent_comps=[(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=lzw(seq2); B2=out[0]
   return Hb2,B2/N2 if N2 else 0.0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(emit_contains.get(v,0),multi_cov.get(v,0),r12(alloc_sym[v]),r12(alloc_sym[v]/Blz0) if Blz0 else 0.0),r12(term),r12(term/H) if H else 0.0,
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 2469, 6.935393258427, 0.871507486704, 1.143720960373, 0.87433913922, 310.256665266521, 295, 294, 394, 242, 0.820338983051, 53, 0.179661016949, 3, 61, 138, 0, 394, 2492, 23, 2848, 379, 2848, 379, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14, 6.134831460674, 269, 6.095505617978, 2158, 6.193820224719, 19, 6.112359550562, 7.738764044944, 7.938202247191, 8.696629213483, 7.72191011236, 6.983146067416), [(-17, 0.993161705551, 17), (-280, 0.89814477992, 280), (-286, 0.896188747731, 286), (-357, 0.873673036093, 357), (-627, 0.797480620155, 627), (293, 1.134650735294, -293), (264, 1.119727891156, -264), (293.0, 1.134650735294, -293.0), (147, 1.06330749354, -147), (-23, 0.99077046549, 23), (-379, 0.866924157303, 379), (310.256665266521, 1.143720960373, -310.256665266521), (308.256665266521, 1.142662323799, -308.256665266521), (299, 1.137788018433, -299), (285, 1.130494505495, -285), (-126.102569979442, 0.95140748137, 126.102569979442), (-139, 0.946702453988, 139), (232.325943202782, 1.10387116643, -232.325943202782), (97.469905686912, 1.041100007932, -97.469905686912), (332.198425932584, 1.155465266389, -332.198425932584), (-351, 0.875531914894, 351)], ([(1, 242, 0.820338983051), (2, 45, 0.152542372881), (3, 8, 0.027118644068)], [(1, 242), (2, 90), (3, 24)], (1.206779661017, 1.0, 0.46718210683, 1, 3), (8.369491525424, 8.0, 0.655421778365, 7, 9), (75.457627118644, 63.0, 65.165687663115, 0, 354), [(2, 241, 0.819727891156), (3, 45, 0.15306122449), (4, 8, 0.027210884354)], [(7, 29, 0.098305084746), (8, 128, 0.433898305085), (9, 138, 0.467796610169)], ('read', 'root', 'REQUIRED'), True), [(1, 1, 2, ('EXPECTED_SUBSCRIBE',), 1, 7, 7, 100), (2, 2, 1, ('EXPECTED_PUBLISH',), 1, 7, 14, 101), (3, 3, 2, ('EXPECTED_SUBSCRIBE',), 1, 7, 21, 102), (4, 4, 7, ('ROS2_ARTIFACT_NAMES',), 1, 7, 28, 103), (5, 5, 8, ('ROS2_ARTIFACT_SUFFIXES',), 1, 7, 35, 104), (6, 6, 6, ('REQUIRED',), 1, 7, 42, 105), (7, 7, 67, ('read',), 1, 7, 49, 106), (8, 8, 74, ('root',), 1, 7, 56, 107), (9, 9, 5, ('Path',), 1, 7, 63, 108), (10, 10, 69, ('rel',), 1, 7, 70, 109)], [(286, 346, 96, ('warning',), 1, 9, 2388, 385), (287, 347, 35, ('errors',), 1, 9, 2397, 386), (288, 348, 34, ('error',), 1, 9, 2406, 387), (289, 349, 290, ('errors', 'print'), 2, 9, 2415, 388), (290, 351, 34, ('error',), 1, 9, 2424, 389), (291, 352, 63, ('print',), 1, 9, 2433, 390), (292, 353, 13, ('__name__',), 1, 9, 2442, 391), (293, 354, 38, ('exit',), 1, 9, 2451, 392), (294, 355, 87, ('sys',), 1, 9, 2460, 393), (295, 356, 50, ('main',), 1, 9, 2469, 394)], ((100, ('EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH'), 2, 1), (101, ('EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE'), 2, 2), (102, ('EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES'), 2, 3), (103, ('ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES'), 2, 4), (104, ('ROS2_ARTIFACT_SUFFIXES', 'REQUIRED'), 2, 5), (105, ('REQUIRED', 'read'), 2, 6), (106, ('read', 'root'), 2, 7), (107, ('root', 'Path'), 2, 8), (108, ('Path', 'rel'), 2, 9), (109, ('rel', 'str'), 2, 10)), ((384, ('print', 'warning'), 2, 285), (385, ('warning', 'errors'), 2, 286), (386, ('errors', 'error'), 2, 287), (387, ('error', 'errors'), 2, 288), (388, ('errors', 'print', 'error'), 3, 289), (389, ('error', 'print'), 2, 290), (390, ('print', '__name__'), 2, 291), (391, ('__name__', 'exit'), 2, 292), (392, ('exit', 'sys'), 2, 293), (393, ('sys', 'main'), 2, 294)), [(1, 1, 7, 7.0, 0.0, 0.0), (2, 2, 14, 7.0, 0.0, 1.0), (4, 4, 28, 7.0, 0.0, 1.0), (8, 8, 56, 7.0, 0.0, 1.0), (16, 16, 112, 7.0, 0.0, 1.0), (32, 28, 196, 6.125, -0.875, 0.875), (64, 55, 411, 6.421875, 0.296875, 1.048469387755), (128, 102, 787, 6.1484375, -0.2734375, 0.957420924574), (256, 210, 1704, 6.65625, 0.5078125, 1.082592121982), (356, 295, 2469, 6.935393258427, 0.279143258427, 1.041937015351)], [(7.457865168539, 295, 394, 0.522471910112, 1.075334143378, 1), (5.800561797753, 295, 394, -1.134831460674, 0.836371000405, 1), (5.14606741573, 295, 394, -1.789325842697, 0.742000810045, 1), (6.839887640449, 308, 256, -0.095505617978, 0.986229242608, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.556179775281, 299, 241, -0.379213483146, 0.94532199271, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.941011235955, 295, 394, 0.005617977528, 1.000810044552, 1), (7.137640449438, 303, 402, 0.202247191011, 1.029161603888, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.935393258427, 295, 394, 0.0, 1.0, 1), (6.98595505618, 297, 396, 0.050561797753, 1.007290400972, 1), (6.38202247191, 280, 348, -0.553370786517, 0.920210611584, 1), (6.478395061728, 261, 328, -0.456998196699, 0.934106375851, 1), (6.38202247191, 280, 348, -0.553370786517, 0.920210611584, 1), (5.474719101124, 237, 337, -1.460674157303, 0.789388416363, 1), (6.839887640449, 291, 391, -0.095505617978, 0.986229242608, 1), (6.991573033708, 297, 397, 0.056179775281, 1.008100445525, 1)], 0.5979897507806657, [], [(6.946778711485, 0.011385453058, 1.001641644912), (6.923943661972, -0.011449596455, 0.998349106384)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.840348008067, 5.352420222919, 5.364102478771, 5.502342506355, 6.028044019701, 4.236764789041, 4.293229025659, 13.169796430639, 4.225082533188, 1495.811615648362, 4.252341130177, 186.456591570625, 5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.919260295692, 1.151595912307, 0.047752808989, 1.006885378696, 12.308229016769), (1.658024340636, 1.273426051059, 0.786516853933, 1.113406237343, 22.199744072005), (1.674878273221, 1.27620544586, 0.803370786517, 1.115836371, 22.425406012429), (1.874316475468, 1.309094950998, 1.002808988764, 1.144592952612, 25.095738974108), (2.63274344176, 1.434167717017, 1.761235955056, 1.253948967193, 35.250526293172), (0.048473778839, 1.007993847619, -0.823033707865, 0.881328473066, 0.649028761547), (0.129934452996, 1.021427589154, -0.741573033708, 0.893074119077, 1.739728140262), (12.936114228277, 3.133304405007, 12.064606741573, 2.739570676387, 173.205192538823), (0.031619846254, 1.005214452819, -0.839887640449, 0.878898339409, 0.423366821124), (2151.936114228277, 355.877416105537, 2151.064606741573, 311.157553665452, 28812.864699464484), (0.070945688951, 1.011699707353, -0.800561797753, 0.884568651276, 0.949911348779), (262.936114228277, 44.360993944573, 262.064606741573, 38.786553260429, 3520.523975489461), (1.225728188893, 1.202135764926, 0.354220702189, 1.051074349931, 16.411611957897), (7.936114228277, 2.308750614216, 7.064606741573, 2.018631024706, 106.25881687981), (1.261956924906, 1.208110273249, 0.390449438202, 1.056298096395, 16.896688472049), (-5.148155434645, 0.151013784156, -6.019662921348, 0.132037262049, -68.930069535741), (0.218906522651, 1.036100040616, -0.652600964053, 0.905902817658, 2.93099965992), (0.597715616797, 1.098569735529, -0.273791869907, 0.960522516935, 8.002978843865), (-4.061076782959, 0.330284748783, -4.932584269663, 0.288780882949, -54.374874378416), (-0.061634159174, 0.989835864082, -0.933141645878, 0.86545223737, -0.825236714702), (-5.178731710099, 0.145971427389, -6.050239196802, 0.127628532174, -69.339463700301), (1.857462542883, 1.306315556197, 0.98595505618, 1.142162818955, 24.870077033685), (-1.183196576925, 0.804878155449, -2.054704063629, 0.703736473612, -15.842144503458), (0.048473778839, 1.007993847619, -0.823033707865, 0.881328473066, 0.649028761547), (-6.015411992885, 0.007993847619, -6.886919479588, 0.006989333846, -80.542006203878), (0.458586138389, 1.075625787763, -0.412921348315, 0.940461725395, 6.140135978523), (0.936114228277, 1.154375307108, 0.064606741573, 1.009315512353, 12.533890957192), (-0.0, 1.0, -0.871507486704, 0.87433913922, -0.0), (0.005617977528, 1.000926464933, -0.865889509176, 0.875149183772, 0.075220646808), (0.478011526451, 1.078829243235, -0.393495960252, 0.943262631896, 6.400227843829), (-0.552504742093, 0.908886024095, -1.424012228797, 0.794674623956, -7.397638003508), (0.209358937095, 1.034525541044, -0.662148549609, 0.904526171057, 2.803164410067), (-0.200160245632, 0.96699142214, -1.071667732336, 0.845478447666, -2.68000059922), (0.185427390534, 1.030578971556, -0.68608009617, 0.901075530888, 2.48273834883), (0.105689165948, 1.017429280486, -0.765818320756, 0.889578241317, 1.415101321329), (0.0, 1.0, -0.871507486704, 0.87433913922, 0.0), (0.132422115864, 1.021837831524, -0.73908537084, 0.893432810037, 1.773036142836), (-0.386176480156, 0.936315343875, -1.25768396686, 0.818657151802, -5.170623142241), (0.323094682086, 1.05328178898, -0.548412804618, 0.920925492732, 4.326003592074), (-0.179917979484, 0.970329589597, -1.051425466187, 0.848397138128, -2.408971328464), (0.068375938267, 1.011275927819, -0.803131548437, 0.884198124243, 0.915504249847), (-0.03606102124, 0.994053149647, -0.907568507943, 0.869139575201, -0.482830934911), (-0.165055669796, 0.972780544356, -1.036563156499, 0.850540103802, -2.209975774957), (0.194371837518, 1.03205400709, -0.677135649186, 0.902365212187, 2.602498010404), (0.20059945091, 1.033081007536, -0.670908035794, 0.903263158873, 2.685881239524), (0.182542676731, 1.030103251216, -0.688964809973, 0.900659589976, 2.444114122042), (0.286619376895, 1.047266618747, -0.584888109808, 0.915666193968, 3.837625695358), (0.23295597089, 1.038416945777, -0.638551515813, 0.907928578522, 3.119111587846), (0.300947414782, 1.049629466338, -0.570560071921, 0.917732124097, 4.029467736727), (-5.989199129604, 0.012316630776, -6.860706616308, 0.010768912351, -80.191034965426), (0.283846761709, 1.046809384674, -0.587660724995, 0.915266416323, 3.80050238779), (-6.032763373653, 0.005132418261, -6.904270860357, 0.004487474165, -80.774328614906), (-4.652313128904, 0.232783514723, -5.523820615608, 0.203531737887, -62.291100482196), (-0.529216437397, 0.912726516079, -1.4007239241, 0.798032516412, -7.085824484574), (-5.970677946048, 0.015370973198, -6.842185432752, 0.013439443475, -79.94304974302)], [(55.363120125424, 1.827578215845, -0.133489525135, 0.998909349041), (53.768917226873, 1.803747774434, -1.727692423686, 0.985884215281), (64.253372458864, 1.960471361098, 8.756762808305, 1.071545477041), (114.682513718101, 2.71429554325, 59.185904067543, 1.483567253486), (80.511444023072, 2.203500038451, 25.014834372513, 1.204378980849), (54.102250560206, 1.808730503093, -1.394359090352, 0.98860765234), (54.102250560206, 1.808730503093, -1.394359090352, 0.98860765234), (65.012362919757, 1.971816891662, 9.515753269198, 1.077746665287), (74.026225872756, 2.106557791445, 18.529616222197, 1.151392730514), (48.870747454563, 1.730529021736, -6.625862195995, 0.945864644047), (42.978793770083, 1.642455002298, -12.517815880476, 0.897725549008), (-50.046486925309, 0.251895805996, -105.543096575868, 0.137680058458), (-61.597760039762, 0.079225227222, -117.09436969032, 0.04330256263), (-66.616850563389, 0.004198928645, -122.113460213948, 0.002295031229)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.113406237343, 0.113406237343, 8.75, 253.15625, 8.75), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.144997974889, 0.258404212232, 7.782608695652, 151.95652173913, 7.782608695652), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.128122046713, 0.386526258944, 7.531746031746, 152.785714285714, 7.531746031746), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.127784528149, 0.514310787093, 7.8875, 188.5, 7.8875), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.100918050493, 0.615228837586, 7.119047619048, 91.285714285714, 7.119047619048), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.008775482652, 0.624004320238, 3.611111111111, 7.0, 3.611111111111), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.035844471446, 0.659848791684, 6.321428571429, 129.5, 6.321428571429), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.044754961523, 0.704603753206, 6.90625, 72.0, 6.90625), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.048737680572, 0.753341433779, 6.685185185185, 145.5, 6.685185185185), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.753341433779, 0.0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.246658566221, 1.0, 5.691588785047, 16.857142857143, 5.691588785047)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (5, 2, 31.0, 0.012555690563), 0.059908607, 0.014253212128, 6.929577464789, -0.005815793638, 0.999161432752, 6.063201619417, -0.000684152306, -0.005815793638, 6.900284900285, -0.035108358142, 0.994937798502, 6.042198655586, -0.021687116137, -0.035108358142), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (4, 0, 30.0, 0.012150668287), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.90625, -0.029143258427, 0.995797893884, 6.042903872357, -0.020981899366, -0.029143258427), ('Path', 8, 0.022471910112, 5.475733430966, (8, 4, 50.5, 0.020453624949), 0.085291891892, 0.020292300035, 6.929577464789, -0.005815793638, 0.999161432752, 6.065282957646, 0.001397185922, -0.005815793638, 6.959770114943, 0.024376856516, 1.003514848489, 6.044616580071, -0.019269191652, 0.024376856516), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (11, 5, 64.166666666667, 0.025988929391), 0.107436488872, 0.025560852487, 6.929577464789, -0.005815793638, 0.999161432752, 6.066651834577, 0.002766062854, -0.005815793638, 6.994202898551, 0.058809640124, 1.008479640293, 6.052006120113, -0.01187965161, 0.058809640124), ('_', 3, 0.008426966292, 6.890770930245, (3, 2, 16.5, 0.006682867558), 0.040249874513, 0.009576086447, 6.954929577465, 0.019536319038, 1.002816901408, 6.060793864566, -0.003091907158, 0.019536319038, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('append', 16, 0.044943820225, 4.475733430966, (16, 12, 77.333333333333, 0.031321722695), 0.139431101511, 0.033172880603, 6.954929577465, 0.019536319038, 1.002816901408, 6.0682354239, 0.004349652177, 0.019536319038, 7.070588235294, 0.135194976867, 1.019493483906, 6.072279857636, 0.008394085913, 0.135194976867), ('args', 4, 0.011235955056, 6.475733430966, (4, 0, 36.0, 0.014580801944), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.90625, -0.029143258427, 0.995797893884, 6.042903872357, -0.020981899366, -0.029143258427), ('artifacts', 4, 0.011235955056, 6.475733430966, (4, 1, 28.0, 0.011340623734), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.931818181818, -0.003575076609, 0.999484517103, 6.042903872357, -0.020981899366, -0.003575076609), ('base', 5, 0.01404494382, 6.153805336079, (5, 0, 45.0, 0.01822600243), 0.059908607, 0.014253212128, 6.929577464789, -0.005815793638, 0.999161432752, 6.063201619417, -0.000684152306, -0.005815793638, 6.900284900285, -0.035108358142, 0.994937798502, 6.042198655586, -0.021687116137, -0.035108358142), ('bool', 3, 0.008426966292, 6.890770930245, (3, 1, 22.5, 0.009113001215), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.886685552408, -0.048707706019, 0.992976936678, 6.044649361406, -0.019236410317, -0.048707706019), ('check', 5, 0.01404494382, 6.153805336079, (5, 2, 32.5, 0.013163223977), 0.059908607, 0.014253212128, 6.954929577465, 0.019536319038, 1.002816901408, 6.063201619417, -0.000684152306, 0.019536319038, 6.951566951567, 0.01617369314, 1.00233205134, 6.042198655586, -0.021687116137, 0.01617369314), ('documented', 3, 0.008426966292, 6.890770930245, (3, 0, 24.0, 0.009720534629), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('dst', 3, 0.008426966292, 6.890770930245, (3, 0, 27.0, 0.010935601458), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('errors', 23, 0.064606741573, 3.952171474909, (23, 12, 139.166666666667, 0.056365600108), 0.176986066975, 0.04210780525, 6.954929577465, 0.019536319038, 1.002816901408, 6.069750320557, 0.005864548834, 0.019536319038, 7.03003003003, 0.094636771603, 1.013645480231, 6.113384848449, 0.049499076726, 0.094636771603), ('failures', 5, 0.01404494382, 6.153805336079, (5, 2, 36.0, 0.014580801944), 0.059908607, 0.014253212128, 6.929577464789, -0.005815793638, 0.999161432752, 6.063201619417, -0.000684152306, -0.005815793638, 6.951566951567, 0.01617369314, 1.00233205134, 6.042198655586, -0.021687116137, 0.01617369314), ('findall', 3, 0.008426966292, 6.890770930245, (3, 2, 14.666666666667, 0.005940326718), 0.040249874513, 0.009576086447, 6.980281690141, 0.044888431714, 1.006472370065, 6.060793864566, -0.003091907158, 0.044888431714, 6.937677053824, 0.002283795397, 1.000329295732, 6.044649361406, -0.019236410317, 0.002283795397), ('list', 7, 0.019662921348, 5.668378508909, (7, 5, 34.5, 0.01397326853), 0.077256022676, 0.018380438714, 6.904225352113, -0.031167906314, 0.995505964096, 6.064700405264, 0.000814633541, -0.031167906314, 6.965616045845, 0.030222787418, 1.004357761167, 6.043168377395, -0.020717394328, 0.030222787418), ('main', 5, 0.01404494382, 6.153805336079, (5, 0, 42.0, 0.017010935601), 0.059908607, 0.014253212128, 6.929577464789, -0.005815793638, 0.999161432752, 6.063201619417, -0.000684152306, -0.005815793638, 6.874643874644, -0.060749383783, 0.991240672083, 6.042198655586, -0.021687116137, -0.060749383783), ('missing', 4, 0.011235955056, 6.475733430966, (4, 0, 36.0, 0.014580801944), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.90625, -0.029143258427, 0.995797893884, 6.042903872357, -0.020981899366, -0.029143258427), ('name', 4, 0.011235955056, 6.475733430966, (4, 0, 35.0, 0.014175779668), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.90625, -0.029143258427, 0.995797893884, 6.042903872357, -0.020981899366, -0.029143258427), ('needle', 3, 0.008426966292, 6.890770930245, (3, 0, 27.0, 0.010935601458), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.886685552408, -0.048707706019, 0.992976936678, 6.044649361406, -0.019236410317, -0.048707706019), ('ok', 9, 0.025280898876, 5.305808429524, (9, 4, 63.0, 0.025516403402), 0.092975717364, 0.022120404542, 6.954929577465, 0.019536319038, 1.002816901408, 6.065792280089, 0.001906508366, 0.019536319038, 6.953890489914, 0.018497231487, 1.002667077525, 6.046606141692, -0.017279630031, 0.018497231487), ('parser', 4, 0.011235955056, 6.475733430966, (4, 1, 31.5, 0.012758201701), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.931818181818, -0.003575076609, 0.999484517103, 6.042903872357, -0.020981899366, -0.003575076609), ('path', 8, 0.022471910112, 5.475733430966, (8, 1, 60.0, 0.024301336574), 0.085291891892, 0.020292300035, 6.929577464789, -0.005815793638, 0.999161432752, 6.065282957646, 0.001397185922, -0.005815793638, 6.908045977011, -0.027347281415, 0.996056852092, 6.044616580071, -0.019269191652, -0.027347281415), ('print', 7, 0.019662921348, 5.668378508909, (7, 2, 54.0, 0.021871202916), 0.077256022676, 0.018380438714, 6.954929577465, 0.019536319038, 1.002816901408, 6.064700405264, 0.000814633541, 0.019536319038, 6.888252148997, -0.04714110943, 0.993202820998, 6.043168377395, -0.020717394328, -0.04714110943), ('published', 3, 0.008426966292, 6.890770930245, (3, 0, 24.0, 0.009720534629), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (4, 1, 28.0, 0.011340623734), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.90625, -0.029143258427, 0.995797893884, 6.042903872357, -0.020981899366, -0.029143258427), ('re', 5, 0.01404494382, 6.153805336079, (5, 2, 30.666666666667, 0.012420683138), 0.059908607, 0.014253212128, 6.929577464789, -0.005815793638, 0.999161432752, 6.063201619417, -0.000684152306, -0.005815793638, 6.951566951567, 0.01617369314, 1.00233205134, 6.042198655586, -0.021687116137, 0.01617369314), ('read', 6, 0.016853932584, 5.890770930245, (6, 5, 21.666666666667, 0.008775482652), 0.068817493173, 0.016372778094, 6.980281690141, 0.044888431714, 1.006472370065, 6.064019912531, 0.000134140808, 0.044888431714, 7.022857142857, 0.08746388443, 1.012611236475, 6.042331135586, -0.021554636137, 0.08746388443), ('read_text', 3, 0.008426966292, 6.890770930245, (3, 0, 24.0, 0.009720534629), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('rel', 16, 0.044943820225, 4.475733430966, (16, 4, 113.0, 0.045767517213), 0.139431101511, 0.033172880603, 6.954929577465, 0.019536319038, 1.002816901408, 6.0682354239, 0.004349652177, 0.019536319038, 6.938235294118, 0.002842035691, 1.000409787244, 6.072279857636, 0.008394085913, 0.002842035691), ('replace', 3, 0.008426966292, 6.890770930245, (3, 0, 27.0, 0.010935601458), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('root', 15, 0.042134831461, 4.568842835358, (15, 11, 69.666666666667, 0.02821655191), 0.133435977377, 0.031746545051, 7.005633802817, 0.07024054439, 1.010127838721, 6.067964294208, 0.004078522485, 0.07024054439, 7.076246334311, 0.140853075884, 1.020309313493, 6.067544621821, 0.003658850097, 0.140853075884), ('s', 5, 0.01404494382, 6.153805336079, (4, 2, 32.0, 0.012960712839), 0.059908607, 0.014253212128, 6.954929577465, 0.019536319038, 1.002816901408, 6.063201619417, -0.000684152306, 0.019536319038, 6.925925925926, -0.009467332501, 0.998634924921, 6.042198655586, -0.021687116137, -0.009467332501), ('sdf', 4, 0.011235955056, 6.475733430966, (4, 1, 28.0, 0.011340623734), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.931818181818, -0.003575076609, 0.999484517103, 6.042903872357, -0.020981899366, -0.003575076609), ('self_test', 3, 0.008426966292, 6.890770930245, (3, 1, 21.5, 0.008707978939), 0.040249874513, 0.009576086447, 6.954929577465, 0.019536319038, 1.002816901408, 6.060793864566, -0.003091907158, 0.019536319038, 6.937677053824, 0.002283795397, 1.000329295732, 6.044649361406, -0.019236410317, 0.002283795397), ('set', 3, 0.008426966292, 6.890770930245, (3, 2, 14.666666666667, 0.005940326718), 0.040249874513, 0.009576086447, 6.954929577465, 0.019536319038, 1.002816901408, 6.060793864566, -0.003091907158, 0.019536319038, 6.937677053824, 0.002283795397, 1.000329295732, 6.044649361406, -0.019236410317, 0.002283795397), ('shutil', 3, 0.008426966292, 6.890770930245, (3, 1, 22.5, 0.009113001215), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('sorted', 9, 0.025280898876, 5.305808429524, (9, 3, 57.333333333333, 0.02322127717), 0.092975717364, 0.022120404542, 6.954929577465, 0.019536319038, 1.002816901408, 6.065792280089, 0.001906508366, 0.019536319038, 6.824207492795, -0.111185765632, 0.983968354571, 6.046606141692, -0.017279630031, -0.111185765632), ('str', 13, 0.036516853933, 4.775293712825, (12, 8, 70.5, 0.028554070474), 0.120870106332, 0.028756924118, 6.929577464789, -0.005815793638, 0.999161432752, 6.067360847171, 0.003475075448, -0.005815793638, 7.008746355685, 0.073353097258, 1.010576631277, 6.05905587301, -0.004829898713, 0.073353097258), ('subscribed', 3, 0.008426966292, 6.890770930245, (3, 0, 24.0, 0.009720534629), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('target', 3, 0.008426966292, 6.890770930245, (3, 0, 27.0, 0.010935601458), 0.040249874513, 0.009576086447, 6.929577464789, -0.005815793638, 0.999161432752, 6.060793864566, -0.003091907158, -0.005815793638, 6.912181303116, -0.023211955311, 0.996653116205, 6.044649361406, -0.019236410317, -0.023211955311), ('tmp', 4, 0.011235955056, 6.475733430966, (4, 2, 27.0, 0.010935601458), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.957386363636, 0.021993105209, 1.003171140322, 6.042903872357, -0.020981899366, 0.021993105209), ('warnings', 13, 0.036516853933, 4.775293712825, (13, 7, 75.166666666667, 0.03044417443), 0.120870106332, 0.028756924118, 6.929577464789, -0.005815793638, 0.999161432752, 6.067360847171, 0.003475075448, -0.005815793638, 6.98250728863, 0.047114030203, 1.006793274505, 6.05905587301, -0.004829898713, 0.047114030203), ('work', 4, 0.011235955056, 6.475733430966, (4, 0, 36.0, 0.014580801944), 0.050434116514, 0.011999079885, 6.929577464789, -0.005815793638, 0.999161432752, 6.062174780046, -0.001710991677, -0.005815793638, 6.90625, -0.029143258427, 0.995797893884, 6.042903872357, -0.020981899366, -0.029143258427)], (45, (-0.000606342688, -0.023211955311, -0.111185765632, 0.140853075884), (0.00376167115, -0.005815793638, -0.031167906314, 0.07024054439)), ((1, 22, 4, 4, 12, 2), (['sorted'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', '_', 'args', 'base', 'bool', 'documented', 'dst', 'main', 'missing', 'name', 'needle', 'path', 'print', 'published', 'rcl_hits', 'read_text', 'replace', 'shutil', 'subscribed', 'target', 'work'], ['artifacts', 'parser', 's', 'sdf'], ['findall', 'rel', 'self_test', 'set'], ['Path', 'REQUIRED', 'check', 'errors', 'failures', 'list', 'ok', 're', 'read', 'str', 'tmp', 'warnings'], ['append', 'root']), [('errors', 23, 3.952171474909, 139.166666666667, 0.094636771603, 0.019536319038), ('append', 16, 4.475733430966, 77.333333333333, 0.135194976867, 0.019536319038), ('rel', 16, 4.475733430966, 113.0, 0.002842035691, 0.019536319038), ('root', 15, 4.568842835358, 69.666666666667, 0.140853075884, 0.07024054439), ('str', 13, 4.775293712825, 70.5, 0.073353097258, -0.005815793638), ('warnings', 13, 4.775293712825, 75.166666666667, 0.047114030203, -0.005815793638), ('REQUIRED', 11, 5.016301812329, 64.166666666667, 0.058809640124, -0.005815793638), ('ok', 9, 5.305808429524, 63.0, 0.018497231487, 0.019536319038), ('sorted', 9, 5.305808429524, 57.333333333333, -0.111185765632, 0.019536319038), ('Path', 8, 5.475733430966, 50.5, 0.024376856516, -0.005815793638)], [('_', 3, 6.890770930245, 16.5, -0.023211955311, 0.019536319038), ('bool', 3, 6.890770930245, 22.5, -0.048707706019, -0.005815793638), ('documented', 3, 6.890770930245, 24.0, -0.023211955311, -0.005815793638), ('dst', 3, 6.890770930245, 27.0, -0.023211955311, -0.005815793638), ('findall', 3, 6.890770930245, 14.666666666667, 0.002283795397, 0.044888431714), ('needle', 3, 6.890770930245, 27.0, -0.048707706019, -0.005815793638), ('published', 3, 6.890770930245, 24.0, -0.023211955311, -0.005815793638), ('read_text', 3, 6.890770930245, 24.0, -0.023211955311, -0.005815793638), ('replace', 3, 6.890770930245, 27.0, -0.023211955311, -0.005815793638), ('self_test', 3, 6.890770930245, 21.5, 0.002283795397, 0.019536319038)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-lzw inventory")
 if any("identifier-lzw" in t for t in md_texts): p.append("md identifier-lzw anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lzw"]))
if __name__=="__main__": unittest.main()
