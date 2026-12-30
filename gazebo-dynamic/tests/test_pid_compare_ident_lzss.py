import ast,collections,math,os,unittest
# Distinct case-sensitively; LZSS flag-bit sliding-window parse profile.
# Prefix rule: token crossing k counted in first prefix >= its end position.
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
 Blz0,lz_tokens,lzdec_ok=lz77(x)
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
 for start,kind,val,ell,charge in lz_tokens:
  for j in range(start,start+ell): alloc[j]=charge/ell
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
 lit_only=N*(1+fixed)
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  len(lz_tokens),len(lits),len(lits)/len(lz_tokens) if lz_tokens else 0.0,
  len(matches),len(matches)/len(lz_tokens) if lz_tokens else 0.0,
  len(lits),covered_match,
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
  Bah0/N if N else 0.0,Blz770/N if N else 0.0,Blzw0/N if N else 0.0))
 totals=(Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
 comp_rows=[tuple(r12(v) for v in (Blz0-Tx,Blz0/Tx if Tx else 0.0,Tx-Blz0)) for Tx in totals]
 def top_counts(counter,reverse=True):
  items=sorted(counter.items(),key=lambda kv:(-kv[1],kv[0])) if reverse else sorted(counter.items(),key=lambda kv:(kv[1],kv[0]))
  return items[:10]
 def dist_counts(vals):
  out=[]
  for l in sorted(set(vals)):
   c=sum(1 for v in vals if v==l)
   out.append((l,c,r12(c/len(vals)) if vals else 0.0))
  return out
 dist=(dist_counts([t[3] for t in matches]),dist_counts([t[2] for t in matches]),
  stats([t[3] for t in matches]),stats([t[2] for t in matches]),
  top_counts(lit_counts),top_counts(lit_counts,False),lzdec_ok)
 cum=0; tok_rows=[]
 for idx,(start,kind,val,ell,charge) in enumerate(lz_tokens):
  cum+=charge
  tok_rows.append((idx+1,start+1,kind,val if kind=="lit" else (val,ell),charge,cum))
 cw_top=tok_rows[:10]; cw_bot=tok_rows[-10:]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  inside=[t for t in lz_tokens if t[0]+t[3]<=k]
  cumk=sum(t[4] for t in inside)
  row=[k,len(inside),cumk,cumk/k if k else 0.0]
  row+=[cumk/k-prev,(cumk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=cumk/k
 merges=pref
 def var_row(seq,**kw):
  out=lz77(seq,**kw)
  B2,toks,ok2=out
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,len(toks),
   sum(1 for t in toks if t[1]=="lit"),sum(1 for t in toks if t[1]=="match"),
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,W=16),var_row(x,W=32),var_row(x,W=128),var_row(x,W=256),
  var_row(x,Lmax=4),var_row(x,Lmax=8),var_row(x,Lmax=32),
  var_row(x,min_match=3),var_row(x,min_match=4),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),
  # match charge without flag: subtract 1 per match; literal index order variants: charge unchanged
  tuple(r12(v) for v in ((Blz0-len(matches))/N if N else 0.0,len(lz_tokens),len(lits),len(matches),
   ((Blz0-len(matches))/N-base) if N else 0.0,((Blz0-len(matches))/N)/base if N and base else 0.0,lzdec_ok)),
  var_row(x,lit_flag=False),
  var_row(x),var_row(x),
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
  out=lz77(seq2); B2=out[0]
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
 ent_comps=[(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=lz77(seq2); B2=out[0]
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 3524, 7.48195329087, 0.801414174841, 1.11996250017, 0.892887038493, 377.466076350301, 382, 339, 0.887434554974, 43, 0.112565445026, 339, 132, 3768, 244, 4239, 715, 3768, 244, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21, 6.743099787686, 393, 6.711252653928, 3149, 6.791932059448, 28, 6.700636942675, 8.636942675159, 9.097664543524, 9.743099787686, 8.755838641189, 7.48195329087, 7.333333333333), [(70, 1.020266357846, -70), (0, 1.0, 0), (-600, 0.854510184287, 600), (-544, 0.866273352999, 544), (-761, 0.822403733956, 761), (-1065, 0.767923294835, 1065), (368, 1.116603295311, -368), (325, 1.101594248203, -325), (368.0, 1.116603295311, -368.0), (208, 1.062726176116, -208), (-244, 0.935244161359, 244), (-244, 0.935244161359, 244), (377.466076350301, 1.11996250017, -377.466076350301), (375.466076350301, 1.119251081759, -375.466076350301), (363, 1.114837076874, -363), (348, 1.109571788413, -348), (-581.6363548885, 0.858332228037, 581.6363548885), (60, 1.017321016166, -60), (331.481788252584, 1.103830821398, -331.481788252584), (278.074603928555, 1.085668821676, -278.074603928555), (568.866962991302, 1.192501303957, -568.866962991302), (-725, 0.829371616851, 725)], ([(2, 25, 0.581395348837), (3, 8, 0.186046511628), (4, 4, 0.093023255814), (5, 1, 0.023255813953), (6, 3, 0.06976744186), (8, 1, 0.023255813953), (11, 1, 0.023255813953)], [(1, 1, 0.023255813953), (2, 4, 0.093023255814), (3, 3, 0.06976744186), (4, 3, 0.06976744186), (5, 1, 0.023255813953), (6, 3, 0.06976744186), (7, 3, 0.06976744186), (8, 3, 0.06976744186), (10, 3, 0.06976744186), (11, 3, 0.06976744186), (12, 2, 0.046511627907), (20, 2, 0.046511627907), (25, 1, 0.023255813953), (26, 1, 0.023255813953), (29, 1, 0.023255813953), (33, 2, 0.046511627907), (34, 1, 0.023255813953), (40, 1, 0.023255813953), (47, 1, 0.023255813953), (57, 1, 0.023255813953), (58, 1, 0.023255813953), (60, 1, 0.023255813953), (62, 1, 0.023255813953)], (3.06976744186, 2.0, 1.86017439589, 2, 11), (16.953488372093, 10.0, 17.585609191096, 1, 62), [('rows', 10), ('p', 8), ('path', 8), ('ki', 7), ('max', 7), ('DT', 6), ('f', 6), ('payload', 6), ('r', 6), ('t', 6)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('add_argument', 1), ('alpha', 1), ('append', 1)], True), [(1, 1, 'lit', 'insert', 9, 9), (2, 2, 'lit', 'path', 9, 18), (3, 3, 'lit', 'sys', 9, 27), (4, 4, 'lit', 'dirname', 9, 36), (5, 5, 'lit', 'path', 9, 45), (6, 6, 'lit', 'os', 9, 54), (7, 7, 'lit', '__file__', 9, 63), (8, 8, 'lit', 'KP', 9, 72), (9, 9, 'lit', 'KD', 9, 81), (10, 10, 'lit', 'KI_PID', 9, 90)], [(373, 462, 'lit', 'out_dir', 9, 3443), (374, 463, 'lit', 'args', 9, 3452), (375, 464, 'lit', 'dpi', 9, 3461), (376, 465, 'lit', 'print', 9, 3470), (377, 466, 'lit', 'dumps', 9, 3479), (378, 467, 'lit', 'json', 9, 3488), (379, 468, 'lit', 'out', 9, 3497), (380, 469, 'lit', 'indent', 9, 3506), (381, 470, 'lit', '__name__', 9, 3515), (382, 471, 'lit', 'main', 9, 3524)], (), (), [(1, 1, 9, 9.0, 0.0, 0.0), (2, 2, 18, 9.0, 0.0, 1.0), (4, 4, 36, 9.0, 0.0, 1.0), (8, 8, 72, 9.0, 0.0, 1.0), (16, 16, 144, 9.0, 0.0, 1.0), (32, 32, 288, 9.0, 0.0, 1.0), (64, 56, 508, 7.9375, -1.0625, 0.881944444444), (128, 115, 1047, 8.1796875, 0.2421875, 1.030511811024), (256, 216, 1988, 7.765625, -0.4140625, 0.949379178606), (471, 382, 3524, 7.48195329087, -0.28367170913, 0.963470846309)], [(7.68152866242, 402, 371, 31, 0.19957537155, 1.026674233825, 1), (7.605095541401, 394, 358, 36, 0.123142250531, 1.016458569807, 1), (7.452229299363, 374, 326, 48, -0.029723991507, 0.996027241771, 1), (7.532908704883, 372, 322, 50, 0.050955414013, 1.006810442679, 1), (7.414012738854, 388, 338, 50, -0.067940552017, 0.990919409762, 1), (7.411889596603, 383, 339, 44, -0.070063694268, 0.990635641317, 1), (7.573248407643, 382, 339, 43, 0.091295116773, 1.012202043133, 1), (7.834394904459, 406, 388, 18, 0.352441613588, 1.047105561862, 1), (8.106157112527, 422, 412, 10, 0.624203821656, 1.083427922815, 1), (7.496815286624, 383, 341, 42, 0.014861995754, 1.001986379115, 1), (7.477707006369, 382, 340, 42, -0.004246284501, 0.99943246311, 1), (7.48195329087, 382, 339, 43, 0.0, 1.0, 1), (7.390658174098, 382, 339, 43, -0.091295116773, 0.987797956867, 1), (6.762208067941, 382, 339, 43, -0.71974522293, 0.903802497162, 1), (7.48195329087, 382, 339, 43, 0.0, 1.0, 1), (7.48195329087, 382, 339, 43, 0.0, 1.0, 1), (7.3991507431, 377, 331, 46, -0.082802547771, 0.988933030647, 1), (6.488322717622, 361, 305, 56, -0.993630573248, 0.867196367764, 1), (6.458233890215, 321, 275, 46, -1.023719400656, 0.863174847415, 1), (6.488322717622, 361, 305, 56, -0.993630573248, 0.867196367764, 1), (6.333333333333, 319, 263, 56, -1.148619957537, 0.846481271283, 1), (7.331210191083, 375, 336, 39, -0.150743099788, 0.979852440409, 1), (7.643312101911, 390, 345, 45, 0.16135881104, 1.021566401816, 1)], 0.589523980963135, [], [(7.485169491525, 0.003216200655, 1.000429861098), (7.478723404255, -0.003229886615, 0.999568309706)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (5.083079324106, 5.186094828648, 6.069084867578, 5.986672463944, 6.306020528024, 6.753402147749, 4.644527604771, 4.707808557561, 19.408121055678, 4.651885855096, 2182.720471583268, 4.673960606069, 272.406841960059, 6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.652794217304, 1.097715798975, -0.148619957537, 0.980136208854, 10.42661233148), (0.801414174841, 1.11996250017, 0.0, 1.0, 12.800411977501), (2.07529952516, 1.310648510414, 1.273885350318, 1.170261066969, 33.147266086247), (1.95640355913, 1.292851149458, 1.154989384289, 1.154370034052, 31.248226369431), (2.417125427495, 1.361815923163, 1.615711252654, 1.215947786606, 38.607005272094), (3.062560671657, 1.458430168354, 2.261146496815, 1.302213393871, 48.916078020526), (0.020097826646, 1.003008413887, -0.781316348195, 0.895573212259, 0.321008124136), (0.111392943419, 1.016674244621, -0.690021231423, 0.907775255392, 1.779199335263), (21.319460883971, 4.191278505176, 20.51804670913, 3.742338251986, 340.520408822375), (0.030713537899, 1.004597463972, -0.770700636943, 0.896992054484, 0.490565241709), (3142.319460883971, 471.369143314255, 3141.51804670913, 420.879398410897, 50190.00777243923), (0.062560671657, 1.009364614228, -0.738853503185, 0.901248581158, 0.999236594428), (386.319460883971, 58.827587590506, 385.51804670913, 52.52639046538, 6170.402782330915), (2.03631089435, 1.304812360048, 1.234896719508, 1.165050043952, 32.5245287396), (14.319460883971, 3.143458878882, 13.51804670913, 2.80675368899, 228.714445494814), (0.67402563981, 1.100893899145, -0.127388535032, 0.982973893303, 10.765726566626), (-5.761218521549, 0.137611737393, -6.562632696391, 0.122871736663, -92.019798106057), (0.097631184921, 1.014614267385, -0.703782989921, 0.905935928419, 1.559392668698), (0.211022234441, 1.031587605547, -0.5903919404, 0.921091202063, 3.370506315031), (-4.72300196104, 0.293020835743, -5.524416135881, 0.261634506243, -75.437112007429), (-0.406371309217, 0.939170880949, -1.207785484058, 0.838573506529, -6.490676527949), (-5.850030641453, 0.124317582781, -6.651444816294, 0.111001558322, -93.438330194769), (2.340692306476, 1.350374762549, 1.539278131635, 1.205732122588, 37.386194025569), (-1.401805974009, 0.790165741168, -2.20322014885, 0.70552874855, -22.390038188911), (0.020097826646, 1.003008413887, -0.781316348195, 0.895573212259, 0.321008124136), (-6.660441289383, 0.003008413887, -7.461855464224, 0.002686173766, -106.382436363733), (0.359800586731, 1.053858016618, -0.44161358811, 0.940976163451, 5.746835886469), (1.319460883971, 1.197508144336, 0.51804670913, 1.069239500568, 21.074799315058), (0.0, 1.0, -0.801414174841, 0.892887038493, 0.0), (0.004246284501, 1.000635620034, -0.79716789034, 0.893454575383, 0.067822847029), (0.511115333778, 1.076508096862, -0.290298841063, 0.961200126521, 8.163677466366), (-0.68696923549, 0.897168593199, -1.488383410332, 0.80107020821, -10.972465307198), (0.293366919456, 1.043913659416, -0.508047255385, 0.932096975798, 4.685738719751), (-0.194147930854, 0.97093828395, -0.995562105695, 0.866938208915, -3.100985205304), (0.184701840492, 1.027647744783, -0.61671233435, 0.917573351453, 2.950109600651), (0.094970887194, 1.014216051361, -0.706443287647, 0.905580366492, 1.516901647258), (0.0, 1.0, -0.801414174841, 0.892887038493, 0.0), (0.167156380737, 1.025021390914, -0.634257794104, 0.915228314125, 2.669868596382), (-0.528159700629, 0.920940557123, -1.32957387547, 0.822295886678, -8.435914874227), (0.369726898004, 1.055343871442, -0.431687276838, 0.942302863964, 5.905381714205), (-0.201175666464, 0.969886312621, -1.002589841305, 0.865998917351, -3.213234169575), (0.047923549253, 1.007173605067, -0.753490625588, 0.899292257477, 0.765448370049), (-0.054750609422, 0.991804462414, -0.856164784263, 0.885569349209, -0.874492089886), (-0.187221477956, 0.971975094419, -0.988635652797, 0.867863963545, -2.990353956927), (0.234595678216, 1.035116279411, -0.566818496626, 0.924241909219, 3.747027970772), (0.223602416104, 1.033470714297, -0.577811758738, 0.922772605458, 3.57144050498), (0.202547144894, 1.030318981953, -0.598867029947, 0.919958464499, 3.235139807732), (0.309166334236, 1.0462786504, -0.492247840605, 0.934208645594, 4.938091403963), (0.258236513792, 1.038655041054, -0.543177661049, 0.927401623623, 4.124626027272), (0.325021341142, 1.048651962888, -0.4763928337, 0.936327745553, 5.191332021197), (-6.61793064872, 0.009371768688, -7.419344823561, 0.00836793079, -105.703444487869), (0.32299278514, 1.048348311346, -0.478421389701, 0.936056619027, 5.158931355778), (-6.660801648883, 0.002954472207, -7.462215823725, 0.002638009939, -106.388192126743), (-5.257581542286, 0.21300041045, -6.058995717127, 0.190185305685, -83.975567015498), (-0.488853417947, 0.926824256328, -1.290267592788, 0.827549365436, -7.808103902784), (-6.625404273702, 0.00825305284, -7.426818448544, 0.007369043909, -105.822815322258)], [(86.674731810364, 1.844986645807, 10.480935818977, 1.058628353105), (84.606549992182, 1.824824068076, 8.412754000795, 1.047059339038), (105.071742243639, 2.024337972477, 28.877946252252, 1.161537715625), (161.065836104842, 2.570220960155, 84.872040113456, 1.47475798177), (116.089876458517, 2.131753087342, 39.89608046713, 1.223171053951), (74.424731810364, 1.725562146938, -1.769064181023, 0.990104192864), (74.424731810364, 1.725562146938, -1.769064181023, 0.990104192864), (96.314328413336, 1.938962482021, 20.120532421949, 1.112550415331), (116.297198720966, 2.133774259366, 40.103402729579, 1.224330775089), (69.24632439307, 1.675078170549, -6.947471598317, 0.961137170851), (62.66816856454, 1.610948132728, -13.525627426846, 0.924340223579), (-78.854168893791, 0.231255542535, -155.047964885178, 0.132691298713), (-95.80186572915, 0.066033485264, -171.995661720537, 0.037889119639), (-102.263166278808, 0.003042662392, -178.456962270195, 0.001745838477)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.132803632236, 0.132803632236, 9.0, 281.942307692308, 9.0), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.145135735906, 0.277939368142, 7.991536458333, 176.4375, 7.991536458333), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.161215947787, 0.439155315929, 8.233695652174, 173.521739130435, 8.233695652174), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.106328036322, 0.545483352251, 7.80625, 214.75, 7.80625), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.0435584563, 0.589041808551, 7.675, 25.5, 7.675), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.108730609156, 0.697772417707, 7.982638888889, 174.5, 7.982638888889), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.035314982974, 0.733087400681, 5.92619047619, 180.0, 5.92619047619), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.071131290201, 0.804218690882, 7.833333333333, 105.75, 7.833333333333), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.068492243663, 0.872710934544, 6.70462962963, 217.5, 6.70462962963), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.872710934544, 0.0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.127289065456, 1.0, 5.537860082305, 120.0, 5.537860082305)], [('DT', 6, 0.012738853503, 6.294620748892, (6, 0, 54.0, 0.015323496027), 0.055580874201, 0.012002961166, 7.478723404255, -0.003229886615, 0.999568309706, 6.68109215425, 0.000553038221, -0.003229886615, 7.462365591398, -0.019587699473, 0.99738200725, 6.667022364246, -0.013516751783, -0.019587699473), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('KD', 3, 0.006369426752, 7.294620748892, (3, 1, 23.5, 0.006668558456), 0.032205387295, 0.006954910634, 7.493617021277, 0.011663730406, 1.001558915159, 6.678655458446, -0.001883657583, 0.011663730406, 7.487179487179, 0.005226196309, 1.000698506941, 6.667384165276, -0.013154950753, 0.005226196309), ('KI_PID', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.457264957265, -0.024688333606, 0.996700282313, 6.667384165276, -0.013154950753, -0.024688333606), ('KP', 3, 0.006369426752, 7.294620748892, (3, 1, 23.5, 0.006668558456), 0.032205387295, 0.006954910634, 7.493617021277, 0.011663730406, 1.001558915159, 6.678655458446, -0.001883657583, 0.011663730406, 7.487179487179, 0.005226196309, 1.000698506941, 6.667384165276, -0.013154950753, 0.005226196309), ('Q_START', 4, 0.008492569002, 6.879583249613, (4, 1, 32.5, 0.009222474461), 0.040497356543, 0.00874560188, 7.493617021277, 0.011663730406, 1.001558915159, 6.679698490352, -0.000840625677, 0.011663730406, 7.468950749465, -0.013002541406, 0.99826214614, 6.66652973132, -0.014009384709, -0.013002541406), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (5, 2, 38.0, 0.010783200908), 0.04825286817, 0.010420442483, 7.493617021277, 0.011663730406, 1.001558915159, 6.680474081792, -6.5034237e-05, 0.011663730406, 7.495708154506, 0.013754863636, 1.001838405441, 6.666460508509, -0.01407860752, 0.013754863636), ('T_END', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('_', 15, 0.031847133758, 4.972692654004, (12, 10, 83.866666666667, 0.023798713583), 0.109770952004, 0.023705573059, 7.478723404255, -0.003229886615, 0.999568309706, 6.684071421262, 0.003532305233, -0.003229886615, 7.59649122807, 0.1145379372, 1.015308560846, 6.690025040516, 0.009485924487, 0.1145379372), ('abs', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('ap', 4, 0.008492569002, 6.879583249613, (4, 1, 32.5, 0.009222474461), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.483940042827, 0.001986751956, 1.000265539209, 6.66652973132, -0.014009384709, 0.001986751956), ('args', 6, 0.012738853503, 6.294620748892, (6, 2, 41.5, 0.011776390465), 0.055580874201, 0.012002961166, 7.478723404255, -0.003229886615, 0.999568309706, 6.68109215425, 0.000553038221, -0.003229886615, 7.501075268817, 0.019121977947, 1.002555746769, 6.667022364246, -0.013516751783, 0.019121977947), ('ax', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.455319148936, -0.026634141934, 0.996440215423, 6.678655458446, -0.001883657583, -0.026634141934, 7.448717948718, -0.033235342153, 0.995557932419, 6.667384165276, -0.013154950753, -0.033235342153), ('axes', 9, 0.019108280255, 5.70965824817, (9, 7, 50.166666666667, 0.014235716988), 0.075623570382, 0.016331279268, 7.478723404255, -0.003229886615, 0.999568309706, 6.682430857406, 0.001891741376, -0.003229886615, 7.551948051948, 0.069994761078, 1.009355145422, 6.671618171492, -0.008920944537, 0.069994761078), ('bench', 4, 0.008492569002, 6.879583249613, (4, 0, 36.0, 0.010215664018), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.453961456103, -0.027991834768, 0.996258753072, 6.66652973132, -0.014009384709, -0.027991834768), ('c', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('col', 9, 0.019108280255, 5.70965824817, (9, 7, 50.166666666667, 0.014235716988), 0.075623570382, 0.016331279268, 7.478723404255, -0.003229886615, 0.999568309706, 6.682430857406, 0.001891741376, -0.003229886615, 7.5670995671, 0.085146276229, 1.011380220234, 6.671618171492, -0.008920944537, 0.085146276229), ('ctl', 5, 0.010615711253, 6.557655154725, (5, 1, 41.5, 0.011776390465), 0.04825286817, 0.010420442483, 7.478723404255, -0.003229886615, 0.999568309706, 6.680474081792, -6.5034237e-05, -0.003229886615, 7.480686695279, -0.001266595592, 0.999830713245, 6.666460508509, -0.01407860752, -0.001266595592), ('default', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('e', 7, 0.014861995754, 6.072228327555, (7, 3, 47.366666666667, 0.013441165342), 0.062553366486, 0.013508704919, 7.506382978723, 0.024429687853, 1.003265148405, 6.681606143442, 0.001067027413, 0.024429687853, 7.463362068966, -0.018591221905, 0.997515191397, 6.668113963956, -0.012425152073, -0.018591221905), ('err', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.457264957265, -0.024688333606, 0.996700282313, 6.667384165276, -0.013154950753, -0.024688333606), ('f', 6, 0.012738853503, 6.294620748892, (6, 0, 54.0, 0.015323496027), 0.055580874201, 0.012002961166, 7.478723404255, -0.003229886615, 0.999568309706, 6.68109215425, 0.000553038221, -0.003229886615, 7.462365591398, -0.019587699473, 0.99738200725, 6.667022364246, -0.013516751783, -0.019587699473), ('fig', 4, 0.008492569002, 6.879583249613, (4, 0, 36.0, 0.010215664018), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.468950749465, -0.013002541406, 0.99826214614, 6.66652973132, -0.014009384709, -0.013002541406), ('float', 7, 0.014861995754, 6.072228327555, (7, 6, 30.083333333333, 0.008536700719), 0.062553366486, 0.013508704919, 7.517021276596, 0.035067985725, 1.004687009443, 6.681606143442, 0.001067027413, 0.035067985725, 7.547413793103, 0.065460502233, 1.008749119339, 6.668113963956, -0.012425152073, 0.065460502233), ('gazebo', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('inertia', 4, 0.008492569002, 6.879583249613, (4, 0, 36.0, 0.010215664018), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.434689507495, -0.047263783376, 0.993682961984, 6.66652973132, -0.014009384709, -0.047263783376), ('join', 3, 0.006369426752, 7.294620748892, (3, 1, 19.833333333333, 0.005628074158), 0.032205387295, 0.006954910634, 7.517021276596, 0.035067985725, 1.004687009443, 6.678655458446, -0.001883657583, 0.035067985725, 7.491452991453, 0.009499700583, 1.001269681888, 6.667384165276, -0.013154950753, 0.009499700583), ('k', 4, 0.008492569002, 6.879583249613, (4, 1, 29.75, 0.008442111237), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.488222698073, 0.006269407202, 1.000837937228, 6.66652973132, -0.014009384709, 0.006269407202), ('key', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.457264957265, -0.024688333606, 0.996700282313, 6.667384165276, -0.013154950753, -0.024688333606), ('ki', 8, 0.016985138004, 5.879583249613, (8, 1, 68.5, 0.019438138479), 0.069221512566, 0.014948723624, 7.478723404255, -0.003229886615, 0.999568309706, 6.682046156411, 0.001507040382, -0.003229886615, 7.455723542117, -0.026229748754, 0.996494264568, 6.669663659895, -0.010875456134, -0.026229748754), ('label', 4, 0.008492569002, 6.879583249613, (4, 1, 28.0, 0.007945516459), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.488222698073, 0.006269407202, 1.000837937228, 6.66652973132, -0.014009384709, 0.006269407202), ('len', 8, 0.016985138004, 5.879583249613, (8, 3, 56.0, 0.015891032917), 0.069221512566, 0.014948723624, 7.478723404255, -0.003229886615, 0.999568309706, 6.682046156411, 0.001507040382, -0.003229886615, 7.509719222462, 0.027765931592, 1.003711053853, 6.669663659895, -0.010875456134, 0.027765931592), ('math', 6, 0.012738853503, 6.294620748892, (6, 3, 38.0, 0.010783200908), 0.055580874201, 0.012002961166, 7.512765957447, 0.030812666576, 1.004118265028, 6.68109215425, 0.000553038221, 0.030812666576, 7.520430107527, 0.038476816656, 1.005142616528, 6.667022364246, -0.013516751783, 0.038476816656), ('max', 8, 0.016985138004, 5.879583249613, (8, 1, 68.5, 0.019438138479), 0.069221512566, 0.014948723624, 7.478723404255, -0.003229886615, 0.999568309706, 6.682046156411, 0.001507040382, -0.003229886615, 7.455723542117, -0.026229748754, 0.996494264568, 6.669663659895, -0.010875456134, -0.026229748754), ('name', 6, 0.012738853503, 6.294620748892, (6, 1, 46.0, 0.013053348468), 0.055580874201, 0.012002961166, 7.478723404255, -0.003229886615, 0.999568309706, 6.68109215425, 0.000553038221, -0.003229886615, 7.481720430108, -0.000232860763, 0.999968877009, 6.667022364246, -0.013516751783, -0.000232860763), ('open', 3, 0.006369426752, 7.294620748892, (3, 1, 19.833333333333, 0.005628074158), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.491452991453, 0.009499700583, 1.001269681888, 6.667384165276, -0.013154950753, 0.009499700583), ('os', 5, 0.010615711253, 6.557655154725, (5, 2, 32.5, 0.009222474461), 0.04825286817, 0.010420442483, 7.478723404255, -0.003229886615, 0.999568309706, 6.680474081792, -6.5034237e-05, -0.003229886615, 7.504291845494, 0.022338554623, 1.002985658124, 6.666460508509, -0.01407860752, 0.022338554623), ('out', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('out_dir', 4, 0.008492569002, 6.879583249613, (4, 2, 23.5, 0.006668558456), 0.040497356543, 0.00874560188, 7.512765957447, 0.030812666576, 1.004118265028, 6.679698490352, -0.000840625677, 0.030812666576, 7.507494646681, 0.02554135581, 1.003413728316, 6.66652973132, -0.014009384709, 0.02554135581), ('p', 12, 0.025477707006, 5.294620748892, (9, 4, 77.5, 0.021992054484), 0.093501947624, 0.020192202127, 7.478723404255, -0.003229886615, 0.999568309706, 6.683359532279, 0.00282041625, -0.003229886615, 7.505446623094, 0.023493332223, 1.003139999852, 6.679539369755, -0.000999746274, 0.023493332223), ('path', 9, 0.019108280255, 5.70965824817, (9, 1, 73.833333333333, 0.020951570185), 0.075623570382, 0.016331279268, 7.478723404255, -0.003229886615, 0.999568309706, 6.682430857406, 0.001891741376, -0.003229886615, 7.471861471861, -0.010091819009, 0.99865117856, 6.671618171492, -0.008920944537, -0.010091819009), ('payload', 6, 0.012738853503, 6.294620748892, (6, 0, 54.0, 0.015323496027), 0.055580874201, 0.012002961166, 7.478723404255, -0.003229886615, 0.999568309706, 6.68109215425, 0.000553038221, -0.003229886615, 7.443010752688, -0.038942538182, 0.99479513749, 6.667022364246, -0.013516751783, -0.038942538182), ('payload_kg', 5, 0.010615711253, 6.557655154725, (5, 1, 41.5, 0.011776390465), 0.04825286817, 0.010420442483, 7.493617021277, 0.011663730406, 1.001558915159, 6.680474081792, -6.5034237e-05, 0.011663730406, 7.465665236052, -0.016288054819, 0.99782302105, 6.666460508509, -0.01407860752, -0.016288054819), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (3, 1, 23.5, 0.006668558456), 0.032205387295, 0.006954910634, 7.493617021277, 0.011663730406, 1.001558915159, 6.678655458446, -0.001883657583, 0.011663730406, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('q', 6, 0.012738853503, 6.294620748892, (6, 2, 45.166666666667, 0.012816874764), 0.055580874201, 0.012002961166, 7.493617021277, 0.011663730406, 1.001558915159, 6.68109215425, 0.000553038221, 0.011663730406, 7.496774193548, 0.014820902678, 1.001980886822, 6.667022364246, -0.013516751783, 0.014820902678), ('qd', 6, 0.012738853503, 6.294620748892, (6, 1, 50.5, 0.01433030647), 0.055580874201, 0.012002961166, 7.493617021277, 0.011663730406, 1.001558915159, 6.68109215425, 0.000553038221, 0.011663730406, 7.477419354839, -0.004533936032, 0.999394017063, 6.667022364246, -0.013516751783, -0.004533936032), ('qdes', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('qq', 4, 0.008492569002, 6.879583249613, (4, 2, 25.7, 0.007292849035), 0.040497356543, 0.00874560188, 7.517021276596, 0.035067985725, 1.004687009443, 6.679698490352, -0.000840625677, 0.035067985725, 7.483940042827, 0.001986751956, 1.000265539209, 6.66652973132, -0.014009384709, 0.001986751956), ('r', 18, 0.03821656051, 4.70965824817, (13, 12, 83.666666666667, 0.023741959894), 0.124757439597, 0.026941978229, 7.463829787234, -0.018123503636, 0.997577704253, 6.684648850409, 0.00410973438, -0.018123503636, 7.600441501104, 0.118488210233, 1.015836534342, 6.70263625353, 0.022097137501, 0.118488210233), ('rows', 18, 0.03821656051, 4.70965824817, (17, 8, 114.366666666667, 0.032453651154), 0.124757439597, 0.026941978229, 7.478723404255, -0.003229886615, 0.999568309706, 6.684648850409, 0.00410973438, -0.003229886615, 7.551876379691, 0.06992308882, 1.009345566071, 6.70263625353, 0.022097137501, 0.06992308882), ('run_step', 3, 0.006369426752, 7.294620748892, (3, 1, 23.5, 0.006668558456), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.487179487179, 0.005226196309, 1.000698506941, 6.667384165276, -0.013154950753, 0.005226196309), ('series', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('sqrt', 3, 0.006369426752, 7.294620748892, (3, 2, 16.333333333333, 0.004634884601), 0.032205387295, 0.006954910634, 7.497872340426, 0.015919049555, 1.002127659574, 6.678655458446, -0.001883657583, 0.015919049555, 7.510683760684, 0.028730469813, 1.003839969149, 6.667384165276, -0.013154950753, 0.028730469813), ('ss', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007661748014), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.472222222222, -0.009731068648, 0.998699394627, 6.667384165276, -0.013154950753, -0.009731068648), ('stats', 4, 0.008492569002, 6.879583249613, (4, 2, 26.25, 0.00744892168), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.488222698073, 0.006269407202, 1.000837937228, 6.66652973132, -0.014009384709, 0.006269407202), ('sum', 7, 0.014861995754, 6.072228327555, (7, 3, 47.0, 0.013337116913), 0.062553366486, 0.013508704919, 7.478723404255, -0.003229886615, 0.999568309706, 6.681606143442, 0.001067027413, -0.003229886615, 7.502155172414, 0.020201881543, 1.002700081216, 6.668113963956, -0.012425152073, 0.020201881543), ('t', 9, 0.019108280255, 5.70965824817, (8, 3, 67.2, 0.019069239501), 0.075623570382, 0.016331279268, 7.478723404255, -0.003229886615, 0.999568309706, 6.682430857406, 0.001891741376, -0.003229886615, 7.471861471861, -0.010091819009, 0.99865117856, 6.671618171492, -0.008920944537, -0.010091819009), ('tau', 8, 0.016985138004, 5.879583249613, (7, 2, 57.666666666667, 0.016363980325), 0.069221512566, 0.014948723624, 7.478723404255, -0.003229886615, 0.999568309706, 6.682046156411, 0.001507040382, -0.003229886615, 7.479481641469, -0.002471649402, 0.999669651854, 6.669663659895, -0.010875456134, -0.002471649402), ('taus', 4, 0.008492569002, 6.879583249613, (4, 0, 36.0, 0.010215664018), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.468950749465, -0.013002541406, 0.99826214614, 6.66652973132, -0.014009384709, -0.013002541406), ('tip', 3, 0.006369426752, 7.294620748892, (3, 1, 19.375, 0.005498013621), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.476495726496, -0.005457564375, 0.999270569574, 6.667384165276, -0.013154950753, -0.005457564375), ('track', 4, 0.008492569002, 6.879583249613, (4, 1, 32.5, 0.009222474461), 0.040497356543, 0.00874560188, 7.478723404255, -0.003229886615, 0.999568309706, 6.679698490352, -0.000840625677, -0.003229886615, 7.483940042827, 0.001986751956, 1.000265539209, 6.66652973132, -0.014009384709, 0.001986751956), ('w', 3, 0.006369426752, 7.294620748892, (3, 1, 20.75, 0.005888195233), 0.032205387295, 0.006954910634, 7.478723404255, -0.003229886615, 0.999568309706, 6.678655458446, -0.001883657583, -0.003229886615, 7.491452991453, 0.009499700583, 1.001269681888, 6.667384165276, -0.013154950753, 0.009499700583), ('x', 18, 0.03821656051, 4.70965824817, (13, 14, 89.166666666667, 0.025302686341), 0.124757439597, 0.026941978229, 7.478723404255, -0.003229886615, 0.999568309706, 6.684648850409, 0.00410973438, -0.003229886615, 7.64238410596, 0.16043081509, 1.021442370575, 6.70263625353, 0.022097137501, 0.16043081509)], (63, (0.007285167453, -0.002471649402, -0.047263783376, 0.16043081509), (0.001700880018, -0.003229886615, -0.026634141934, 0.035067985725)), ((0, 18, 16, 12, 14, 3), ([], ['DT', 'KI_PID', 'Q_START', 'ax', 'bench', 'e', 'err', 'f', 'fig', 'inertia', 'key', 'ki', 'max', 'path', 'payload', 'payload_kg', 't', 'taus'], ['INTEGRAL_CLAMP', 'T_END', 'abs', 'c', 'ctl', 'default', 'gazebo', 'name', 'out', 'plant_coeffs', 'qd', 'qdes', 'series', 'ss', 'tau', 'tip'], ['KD', 'KP', 'ap', 'join', 'k', 'label', 'open', 'qq', 'run_step', 'stats', 'track', 'w'], ['Q_STEP', 'args', 'axes', 'col', 'float', 'len', 'math', 'os', 'out_dir', 'p', 'q', 'rows', 'sqrt', 'sum'], ['_', 'r', 'x']), [('r', 18, 4.70965824817, 83.666666666667, 0.118488210233, -0.018123503636), ('rows', 18, 4.70965824817, 114.366666666667, 0.06992308882, -0.003229886615), ('x', 18, 4.70965824817, 89.166666666667, 0.16043081509, -0.003229886615), ('_', 15, 4.972692654004, 83.866666666667, 0.1145379372, -0.003229886615), ('p', 12, 5.294620748892, 77.5, 0.023493332223, -0.003229886615), ('axes', 9, 5.70965824817, 50.166666666667, 0.069994761078, -0.003229886615), ('col', 9, 5.70965824817, 50.166666666667, 0.085146276229, -0.003229886615), ('path', 9, 5.70965824817, 73.833333333333, -0.010091819009, -0.003229886615), ('t', 9, 5.70965824817, 67.2, -0.010091819009, -0.003229886615), ('ki', 8, 5.879583249613, 68.5, -0.026229748754, -0.003229886615)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 27.0, -0.009731068648, -0.003229886615), ('KD', 3, 7.294620748892, 23.5, 0.005226196309, 0.011663730406), ('KI_PID', 3, 7.294620748892, 27.0, -0.024688333606, -0.003229886615), ('KP', 3, 7.294620748892, 23.5, 0.005226196309, 0.011663730406), ('T_END', 3, 7.294620748892, 27.0, -0.009731068648, -0.003229886615), ('abs', 3, 7.294620748892, 27.0, -0.009731068648, -0.003229886615), ('ax', 3, 7.294620748892, 27.0, -0.033235342153, -0.026634141934), ('c', 3, 7.294620748892, 27.0, -0.009731068648, -0.003229886615), ('default', 3, 7.294620748892, 27.0, -0.009731068648, -0.003229886615), ('err', 3, 7.294620748892, 27.0, -0.024688333606, -0.003229886615)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-lzss inventory")
 if any("identifier-lzss" in t for t in md_texts): p.append("md identifier-lzss anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lzss"]))
if __name__=="__main__": unittest.main()
