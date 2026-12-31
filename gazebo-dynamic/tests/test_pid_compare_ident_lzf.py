import ast,collections,math,os,unittest
# Distinct case-sensitively; LZF-model element-sequence profile.
# Prefix rule: element crossing k counted in first prefix >= its end position.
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
 Blz0,def_header,def_payload,zs_seqs,zs_charges,lz4_split,lzdec_ok,def_syms,lz_tokens,zs_literals,lz4_lit_charge=lzf(x)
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
 for (kind,start,payload,OF),(charge,extra,litc) in zip(zs_seqs,zs_charges):
  if kind=="lit":
   LL=len(payload)
   for pos,sym in payload: alloc[pos]=charge/LL
  else:
   for j in range(start,start+payload): alloc[j]=charge/payload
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
 _lo=lzf(x,min_match=N+1) if N else lzf(x)
 lit_only=_lo[0]
 stored=8+8*N
 lit_elems=[e for e in zs_seqs if e[0]=="lit"]
 match_elems=[e for e in zs_seqs if e[0]=="match"]
 short_c=sum(1 for (kind,start,payload,OF),ch in zip(zs_seqs,zs_charges) if kind=="match" and ch[1]=="short")
 long_c=len(match_elems)-short_c
 ll_classes=[sum(1 for e in lit_elems if len(e[2])==1),
  sum(1 for e in lit_elems if 2<=len(e[2])<=8),
  sum(1 for e in lit_elems if 9<=len(e[2])<=31),
  sum(1 for e in lit_elems if len(e[2])==32)]
 ml_classes=[sum(1 for e in match_elems if e[2]==3),
  sum(1 for e in match_elems if 4<=e[2]<=8),
  sum(1 for e in match_elems if 9<=e[2]<=32),
  sum(1 for e in match_elems if 33<=e[2]<=262)]
 of_classes=[sum(1 for e in match_elems if e[3]<=256),
  sum(1 for e in match_elems if 257<=e[3]<=2048),
  sum(1 for e in match_elems if 2049<=e[3]<=8192)]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  def_header,def_payload,def_header/Blz0 if Blz0 else 0.0,
  def_payload/Blz0 if Blz0 else 0.0,def_payload/N if N else 0.0,
  lz4_split[0],lz4_split[1],lz4_split[2],lz4_split[3],
  lz4_split[0]/Blz0 if Blz0 else 0.0,lz4_split[1]/Blz0 if Blz0 else 0.0,
  lz4_split[2]/Blz0 if Blz0 else 0.0,lz4_split[3]/Blz0 if Blz0 else 0.0,
  len(zs_seqs),len(lit_elems),len(match_elems),short_c,long_c,
  len(zs_literals),covered_match,
  ll_classes[0],ll_classes[1],ll_classes[2],ll_classes[3],
  ml_classes[0],ml_classes[1],ml_classes[2],ml_classes[3],
  of_classes[0],of_classes[1],of_classes[2],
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
  Blzo0/N if N else 0.0,Blzma0/N if N else 0.0))
 totals=(Blzma0,Blzo0,Bsnap0,Blz40,Bzstd0,Bbrot0,Bdef0,Blzss0,Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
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
 dist=(dist_counts([len(e[2]) for e in lit_elems]),
  dist_counts([e[2] for e in match_elems]),
  dist_counts([e[3] for e in match_elems]),
  stats([len(e[2]) for e in lit_elems]),
  stats([e[2] for e in match_elems]),
  stats([e[3] for e in match_elems]),
  top_lit(),top_lit(False),lzdec_ok)
 cum=0; tok_rows=[]
 for idx,((kind,start,payload,OF),ch) in enumerate(zip(zs_seqs,zs_charges)):
  cum+=ch[0]
  tok_rows.append((idx+1,kind,start+1,len(payload) if kind=="lit" else payload,OF,ch[0],cum))
 cw_top=tok_rows[:10]; cw_bot=tok_rows[-10:]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  inside=[(e,ch) for e,ch in zip(zs_seqs,zs_charges) if e[1]+(len(e[2]) if e[0]=="lit" else e[2])<=k]
  payk=sum(ch[0] for e,ch in inside)
  row=[k,len(inside),payk,payk/k if k else 0.0,(def_header+payk)/k if k else 0.0]
  row+=[payk/k-prev,(payk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=payk/k
 merges=pref
 def var_row(seq,**kw):
  out=lzf(seq,**kw)
  B2,header,payload,elems=out[0],out[1],out[2],out[3]
  ok2=out[6]
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,header,payload,len(elems),
   sum(1 for e in elems if e[0]=="lit"),sum(1 for e in elems if e[0]=="match"),
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0,ok2))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,W=256),var_row(x,W=1024),var_row(x,W=65536),
  var_row(x,Lmax=16),var_row(x,Lmax=64),var_row(x,Lmax=128),
  var_row(x,min_match=2),var_row(x,min_match=4),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),
  var_row(x,run_cap=16),var_row(x,run_cap=64),
  var_row(x,lit_huffman=True),var_row(x,header_bits=32),
  var_row(x,short_max=6),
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
  out=lzf(seq2); B2=out[0]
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
 ent_comps=[(Blzma0/N)*math.log(2),(Blzo0/N)*math.log(2),(Bsnap0/N)*math.log(2),(Blz40/N)*math.log(2),(Bzstd0/N)*math.log(2),(Bbrot0/N)*math.log(2),(Bdef0/N)*math.log(2),(Blzss0/N)*math.log(2),(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=lzf(seq2); B2=out[0]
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 3560, 7.55838641189, 0.877847295861, 1.131403660785, 0.883857843722, 413.466076350301, 0, 3560, 0.0, 1.0, 7.55838641189, 352, 3040, 304, 24, 0.098876404494, 0.85393258427, 0.085393258427, 0.006741573034, 44, 24, 20, 19, 1, 380, 91, 2, 6, 11, 5, 9, 10, 1, 0, 19, 1, 0, 3768, 208, 3888, 328, 3776, 216, 3768, 208, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21, 6.743099787686, 393, 6.711252653928, 3149, 6.791932059448, 28, 6.700636942675, 8.636942675159, 9.097664543524, 9.743099787686, 8.755838641189, 7.48195329087, 7.333333333333, 7.48195329087, 7.91932059448, 12.573248407643, 8.131634819533, 7.745222929936, 7.55838641189, 7.711252653928, 9.216560509554), [(-781, 0.820087537434, 781), (-72, 0.980176211454, 72), (0, 1.0, 0), (-88, 0.975877192982, 88), (-270, 0.929503916449, 270), (-2362, 0.601148260723, 2362), (-170, 0.954423592493, 170), (36, 1.010215664018, -36), (106, 1.030689056167, -106), (36, 1.010215664018, -36), (-564, 0.86323957323, 564), (-508, 0.875122910521, 508), (-725, 0.830805134189, 725), (-1029, 0.775768141207, 1029), (404, 1.128010139417, -404), (361, 1.112847764927, -361), (404.0, 1.128010139417, -404.0), (244, 1.073582629674, -244), (-208, 0.944798301486, 208), (-208, 0.944798301486, 208), (413.466076350301, 1.131403660785, -413.466076350301), (411.466076350301, 1.130684974762, -411.466076350301), (399, 1.126225877887, -399), (384, 1.120906801008, -384), (-545.6363548885, 0.867100661694, 545.6363548885), (96, 1.027713625866, -96), (367.481788252584, 1.115107186202, -367.481788252584), (314.074603928555, 1.096759649593, -314.074603928555), (604.866962991302, 1.20468349662, -604.866962991302), (-689, 0.837844198635, 689)], ([(1, 2, 0.083333333333), (2, 1, 0.041666666667), (5, 1, 0.041666666667), (6, 1, 0.041666666667), (7, 1, 0.041666666667), (8, 2, 0.083333333333), (9, 1, 0.041666666667), (10, 2, 0.083333333333), (12, 2, 0.083333333333), (16, 1, 0.041666666667), (19, 1, 0.041666666667), (21, 1, 0.041666666667), (23, 1, 0.041666666667), (24, 1, 0.041666666667), (26, 1, 0.041666666667), (32, 5, 0.208333333333)], [(3, 9, 0.45), (4, 3, 0.15), (5, 3, 0.15), (6, 3, 0.15), (8, 1, 0.05), (11, 1, 0.05)], [(3, 1, 0.05), (4, 2, 0.1), (6, 1, 0.05), (7, 2, 0.1), (10, 2, 0.1), (11, 2, 0.1), (12, 1, 0.05), (20, 1, 0.05), (25, 1, 0.05), (29, 1, 0.05), (33, 1, 0.05), (34, 1, 0.05), (47, 1, 0.05), (58, 1, 0.05), (95, 1, 0.05), (336, 1, 0.05)], (15.833333333333, 12.0, 10.714735440297, 1, 32), (4.55, 4.0, 2.036541185442, 3, 11), (38.1, 11.5, 71.879691151256, 3, 336), [('rows', 12), ('_', 10), ('x', 9), ('ki', 8), ('max', 8), ('p', 8), ('t', 8), ('axes', 7), ('col', 7), ('path', 7)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], True), [(1, 'lit', 1, 32, 0, 264, 264), (2, 'lit', 33, 10, 0, 88, 352), (3, 'match', 43, 8, 10, 16, 368), (4, 'lit', 51, 32, 0, 264, 632), (5, 'lit', 83, 32, 0, 264, 896), (6, 'lit', 115, 9, 0, 80, 976), (7, 'match', 124, 3, 33, 16, 992), (8, 'lit', 127, 23, 0, 192, 1184), (9, 'match', 150, 5, 11, 16, 1200), (10, 'lit', 155, 26, 0, 216, 1416)], [(35, 'match', 381, 4, 6, 16, 2928), (36, 'lit', 385, 24, 0, 200, 3128), (37, 'match', 409, 3, 3, 16, 3144), (38, 'lit', 412, 2, 0, 24, 3168), (39, 'match', 414, 11, 11, 24, 3192), (40, 'lit', 425, 12, 0, 104, 3296), (41, 'match', 437, 3, 4, 16, 3312), (42, 'lit', 440, 19, 0, 160, 3472), (43, 'match', 459, 5, 95, 16, 3488), (44, 'lit', 464, 8, 0, 72, 3560)], (), (), [(1, 0, 0, 0.0, 0.0, 0.0, 0.0), (2, 0, 0, 0.0, 0.0, 0.0, 0.0), (4, 0, 0, 0.0, 0.0, 0.0, 0.0), (8, 0, 0, 0.0, 0.0, 0.0, 0.0), (16, 0, 0, 0.0, 0.0, 0.0, 0.0), (32, 1, 264, 8.25, 8.25, 8.25, 0.0), (64, 3, 368, 5.75, 5.75, -2.5, 0.69696969697), (128, 7, 992, 7.75, 7.75, 2.0, 1.347826086957), (256, 18, 1984, 7.75, 7.75, 0.0, 1.0), (471, 44, 3560, 7.55838641189, 7.55838641189, -0.19161358811, 0.97527566605)], [(7.55838641189, 0, 3560, 42, 23, 19, 0.0, 1.0, 1), (7.55838641189, 0, 3560, 44, 24, 20, 0.0, 1.0, 1), (7.55838641189, 0, 3560, 44, 24, 20, 0.0, 1.0, 1), (7.55838641189, 0, 3560, 44, 24, 20, 0.0, 1.0, 1), (7.55838641189, 0, 3560, 44, 24, 20, 0.0, 1.0, 1), (7.55838641189, 0, 3560, 44, 24, 20, 0.0, 1.0, 1), (7.966029723992, 0, 3752, 100, 46, 54, 0.407643312102, 1.05393258427, 1), (7.660297239915, 0, 3608, 32, 21, 11, 0.101910828025, 1.013483146067, 1), (7.575371549894, 0, 3568, 44, 24, 20, 0.016985138004, 1.002247191011, 1), (7.55838641189, 0, 3560, 44, 24, 20, 0.0, 1.0, 1), (7.55838641189, 0, 3560, 44, 24, 20, 0.0, 1.0, 1), (7.728237791932, 0, 3640, 54, 34, 20, 0.169851380042, 1.022471910112, 1), (7.490445859873, 0, 3528, 40, 20, 20, -0.067940552017, 0.991011235955, 1), (6.626326963907, 0, 3121, 44, 24, 20, -0.932059447983, 0.876685393258, 1), (7.626326963907, 32, 3560, 44, 24, 20, 0.067940552017, 1.008988764045, 1), (7.575371549894, 0, 3568, 44, 24, 20, 0.016985138004, 1.002247191011, 1), (7.55838641189, 0, 3560, 46, 25, 21, 0.0, 1.0, 1), (6.730360934183, 0, 3170, 59, 30, 29, -0.828025477707, 0.890449438202, 1), (6.673031026253, 0, 2796, 49, 26, 23, -0.885355385637, 0.882864498136, 1), (6.730360934183, 0, 3170, 59, 30, 29, -0.828025477707, 0.890449438202, 1), (6.811040339703, 0, 3208, 57, 29, 28, -0.747346072187, 0.901123595506, 1), (7.235668789809, 0, 3408, 51, 26, 25, -0.322717622081, 0.957303370787, 1), (7.405520169851, 0, 3488, 49, 25, 24, -0.152866242038, 0.979775280899, 1), (6.914893617021, 0, 1625, 16, 10, 6, -0.643492794868, 0.914863734162, 1), (6.614406779661, 0, 1561, 23, 12, 11, -0.943979632229, 0.875108312702, 1), (7.224576271186, 0, 1705, 14, 10, 4, -0.333810140703, 0.955835793182, 1), (7.195744680851, 0, 1691, 14, 10, 4, -0.362641731039, 0.952021276596, 1)], 0.589523980963135, [], [(7.557446808511, -0.000939603379, 0.999875687306), (7.602294455067, 0.043908043177, 1.005809182117)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (6.388432931658, 5.345033035655, 5.239074230984, 5.368579436694, 5.636419748502, 8.715111684238, 5.489254742014, 5.186094828648, 5.083079324106, 5.186094828648, 6.069084867578, 5.986672463944, 6.306020528024, 6.753402147749, 4.644527604771, 4.707808557561, 19.408121055678, 4.651885855096, 2182.720471583268, 4.673960606069, 272.406841960059, 6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(2.536021393525, 1.37961328412, 1.658174097665, 1.219382022472, 40.50604498891), (1.030713537899, 1.154285982014, 0.152866242038, 1.020224719101, 16.462845717075), (0.877847295861, 1.131403660785, 0.0, 1.0, 14.021223224026), (1.064683813907, 1.159370942287, 0.186836518047, 1.024719101124, 17.005428493308), (1.451095703504, 1.217212365395, 0.573248407643, 1.075842696629, 23.177307572961), (5.892709291614, 1.882070921114, 5.014861995754, 1.663483146067, 94.120005565457), (1.238781478451, 1.185431363687, 0.36093418259, 1.047752808989, 19.786165221504), (0.801414174841, 1.11996250017, -0.076433121019, 0.989887640449, 12.800411977501), (0.652794217304, 1.097715798975, -0.225053078556, 0.970224719101, 10.42661233148), (0.801414174841, 1.11996250017, -0.076433121019, 0.989887640449, 12.800411977501), (2.07529952516, 1.310648510414, 1.197452229299, 1.158426966292, 33.147266086247), (1.95640355913, 1.292851149458, 1.07855626327, 1.142696629213, 31.248226369431), (2.417125427495, 1.361815923163, 1.539278131635, 1.203651685393, 38.607005272094), (3.062560671657, 1.458430168354, 2.184713375796, 1.28904494382, 48.916078020526), (0.020097826646, 1.003008413887, -0.857749469214, 0.886516853933, 0.321008124136), (0.111392943419, 1.016674244621, -0.766454352442, 0.898595505618, 1.779199335263), (21.319460883971, 4.191278505176, 20.44161358811, 3.704494382022, 340.520408822375), (0.030713537899, 1.004597463972, -0.847133757962, 0.887921348315, 0.490565241709), (3142.319460883971, 471.369143314255, 3141.441613588111, 416.623314606742, 50190.00777243923), (0.062560671657, 1.009364614228, -0.815286624204, 0.892134831461, 0.999236594428), (386.319460883971, 58.827587590506, 385.44161358811, 51.995224719101, 6170.402782330915), (2.03631089435, 1.304812360048, 1.158463598489, 1.153268639014, 32.5245287396), (14.319460883971, 3.143458878882, 13.44161358811, 2.778370786517, 228.714445494814), (0.67402563981, 1.100893899145, -0.203821656051, 0.973033707865, 10.765726566626), (-5.761218521549, 0.137611737393, -6.63906581741, 0.121629213483, -92.019798106057), (0.097631184921, 1.014614267385, -0.78021611094, 0.896774778581, 1.559392668698), (0.211022234441, 1.031587605547, -0.666825061419, 0.911776796649, 3.370506315031), (-4.72300196104, 0.293020835743, -5.6008492569, 0.258988764045, -75.437112007429), (-0.406371309217, 0.939170880949, -1.284218605077, 0.830093549722, -6.490676527949), (-5.850030641453, 0.124317582781, -6.727877937313, 0.109879070653, -93.438330194769), (2.340692306476, 1.350374762549, 1.462845010616, 1.193539325843, 37.386194025569), (-1.401805974009, 0.790165741168, -2.279653269869, 0.698394188172, -22.390038188911), (0.020097826646, 1.003008413887, -0.857749469214, 0.886516853933, 0.321008124136), (-6.660441289383, 0.003008413887, -7.538288585244, 0.002659010211, -106.382436363733), (0.359800586731, 1.053858016618, -0.51804670913, 0.931460674157, 5.746835886469), (1.319460883971, 1.197508144336, 0.44161358811, 1.058426966292, 21.074799315058), (0.0, 1.0, -0.877847295861, 0.883857843722, 0.0), (0.004246284501, 1.000635620034, -0.873601011359, 0.884419641475, 0.067822847029), (0.511115333778, 1.076508096862, -0.366731962082, 0.951480125241, 8.163677466366), (-0.68696923549, 0.897168593199, -1.564816531351, 0.79296949824, -10.972465307198), (0.293366919456, 1.043913659416, -0.584480376404, 0.922671276043, 4.685738719751), (-0.194147930854, 0.97093828395, -1.071995226714, 0.858171418039, -3.100985205304), (0.184701840492, 1.027647744783, -0.693145455369, 0.908294519809, 2.950109600651), (0.094970887194, 1.014216051361, -0.782876408666, 0.896422812224, 1.516901647258), (0.0, 1.0, -0.877847295861, 0.883857843722, 0.0), (0.167156380737, 1.025021390914, -0.710690915123, 0.905973196342, 2.669868596382), (-0.528159700629, 0.920940557123, -1.406006996489, 0.813980535015, -8.435914874227), (0.369726898004, 1.055343871442, -0.508120397857, 0.932773958598, 5.905381714205), (-0.201175666464, 0.969886312621, -1.079022962324, 0.857241624928, -3.213234169575), (0.047923549253, 1.007173605067, -0.829923746607, 0.890198290828, 0.765448370049), (-0.054750609422, 0.991804462414, -0.932597905283, 0.876614153543, -0.874492089886), (-0.187221477956, 0.971975094419, -1.065068773817, 0.859087811105, -2.990353956927), (0.234595678216, 1.035116279411, -0.643251617645, 0.914895642722, 3.747027970772), (0.223602416104, 1.033470714297, -0.654244879757, 0.913441197088, 3.57144050498), (0.202547144894, 1.030318981953, -0.675300150966, 0.910655513734, 3.235139807732), (0.309166334236, 1.0462786504, -0.568680961624, 0.924761591875, 4.938091403963), (0.258236513792, 1.038655041054, -0.619610782068, 0.918023404957, 4.124626027272), (0.325021341142, 1.048651962888, -0.552825954719, 0.926859262732, 5.191332021197), (-6.61793064872, 0.009371768688, -7.49577794458, 0.008283311265, -105.703444487869), (0.32299278514, 1.048348311346, -0.55485451072, 0.926590877936, 5.158931355778), (-6.660801648883, 0.002954472207, -7.538648944744, 0.002611333434, -106.388192126743), (-5.257581542286, 0.21300041045, -6.135428838146, 0.188262083492, -83.975567015498), (-0.488853417947, 0.926824256328, -1.366700713807, 0.819180888707, -7.808103902784), (-6.625404273702, 0.00825305284, -7.503251569563, 0.007294525488, -105.822815322258)], [(86.674731810364, 1.844986645807, 0.754481704661, 1.004002650628), (84.606549992182, 1.824824068076, -1.31370011352, 0.993030602927), (105.071742243639, 2.024337972477, 19.151492137936, 1.101601843434), (161.065836104842, 2.570220960155, 75.14558599914, 1.398659801987), (116.089876458517, 2.131753087342, 30.169626352815, 1.160054873589), (74.424731810364, 1.725562146938, -11.495518295339, 0.939014368091), (74.424731810364, 1.725562146938, -11.495518295339, 0.939014368091), (96.314328413336, 1.938962482021, 10.394078307634, 1.055142310022), (116.297198720966, 2.133774259366, 30.376948615264, 1.16115475259), (69.24632439307, 1.675078170549, -16.673925712632, 0.911542057533), (62.66816856454, 1.610948132728, -23.252081541162, 0.876643849406), (-78.854168893791, 0.231255542535, -164.774418999493, 0.125844367603), (-95.80186572915, 0.066033485264, -181.722115834853, 0.035934023905), (-102.263166278808, 0.003042662392, -188.183416384511, 0.001655752421)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.123262592342, 0.123262592342, 8.43874670651, 281.942307692308, 8.43874670651), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.14158124369, 0.264843836032, 7.875456680246, 176.4375, 7.875456680246), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.150826605826, 0.415670441858, 7.781778503503, 173.521739130435, 7.781778503503), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.105138794411, 0.52080923627, 7.797793918832, 214.75, 7.797793918832), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.042719066677, 0.563528302946, 7.60399386845, 25.5, 7.60399386845), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.105320378002, 0.668848680948, 7.811261368462, 174.5, 7.811261368462), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.039402878509, 0.708251559457, 6.67972607103, 180.0, 6.67972607103), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.074478560304, 0.782730119761, 8.285739833838, 105.75, 8.285739833838), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.075851514571, 0.858581634332, 7.500871996467, 217.5, 7.500871996467), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.858581634332, 0.0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.141418365668, 1.0, 6.215424466391, 120.0, 6.215424466391)], [('DT', 6, 0.012738853503, 6.294620748892, (6, 0, 49.695652173913, 0.013959452858), 0.055580874201, 0.012002961166, 7.557446808511, -0.000939603379, 0.999875687306, 6.68109215425, 0.000553038221, -0.000939603379, 7.552688172043, -0.005698239847, 0.999246103661, 6.667022364246, -0.013516751783, -0.005698239847), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (3, 0, 24.75, 0.006952247191), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('KD', 3, 0.006369426752, 7.294620748892, (3, 1, 21.833333333333, 0.006132958801), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('KI_PID', 3, 0.006369426752, 7.294620748892, (3, 1, 21.833333333333, 0.006132958801), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('KP', 3, 0.006369426752, 7.294620748892, (3, 1, 21.833333333333, 0.006132958801), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('Q_START', 4, 0.008492569002, 6.879583249613, (4, 0, 33.416666666667, 0.00938670412), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.55460385439, -0.0037825575, 0.999499554893, 6.66652973132, -0.014009384709, -0.0037825575), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (5, 0, 41.822185061315, 0.011747804793), 0.04825286817, 0.010420442483, 7.557446808511, -0.000939603379, 0.999875687306, 6.680474081792, -6.5034237e-05, -0.000939603379, 7.55364806867, -0.00473834322, 0.99937310122, 6.666460508509, -0.01407860752, -0.00473834322), ('T_END', 3, 0.006369426752, 7.294620748892, (3, 0, 24.807692307692, 0.006968452895), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('_', 15, 0.031847133758, 4.972692654004, (13, 5, 101.069620958751, 0.028390342966), 0.109770952004, 0.023705573059, 7.557446808511, -0.000939603379, 0.999875687306, 6.684071421262, 0.003532305233, -0.000939603379, 7.614035087719, 0.05564867583, 1.007362507392, 6.690025040516, 0.009485924487, 0.05564867583), ('abs', 3, 0.006369426752, 7.294620748892, (3, 0, 25.397826086957, 0.007134220811), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('ap', 4, 0.008492569002, 6.879583249613, (4, 0, 33.0, 0.009269662921), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.55460385439, -0.0037825575, 0.999499554893, 6.66652973132, -0.014009384709, -0.0037825575), ('args', 6, 0.012738853503, 6.294620748892, (6, 3, 36.080952380952, 0.010135098983), 0.055580874201, 0.012002961166, 7.557446808511, -0.000939603379, 0.999875687306, 6.68109215425, 0.000553038221, -0.000939603379, 7.587096774194, 0.028710362304, 1.003798477709, 6.667022364246, -0.013516751783, 0.028710362304), ('ax', 3, 0.006369426752, 7.294620748892, (3, 0, 25.263157894737, 0.007096392667), 0.032205387295, 0.006954910634, 7.540425531915, -0.017960879975, 0.997623715037, 6.678655458446, -0.001883657583, -0.017960879975, 7.538461538462, -0.019924873428, 0.997363872083, 6.667384165276, -0.013154950753, -0.019924873428), ('axes', 9, 0.019108280255, 5.70965824817, (9, 2, 66.778309409888, 0.018757952081), 0.075623570382, 0.016331279268, 7.557446808511, -0.000939603379, 0.999875687306, 6.682430857406, 0.001891741376, -0.000939603379, 7.5670995671, 0.00871315521, 1.001152779804, 6.671618171492, -0.008920944537, 0.00871315521), ('bench', 4, 0.008492569002, 6.879583249613, (4, 0, 34.309523809524, 0.009637506688), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.55460385439, -0.0037825575, 0.999499554893, 6.66652973132, -0.014009384709, -0.0037825575), ('c', 3, 0.006369426752, 7.294620748892, (3, 0, 25.333333333333, 0.007116104869), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('col', 9, 0.019108280255, 5.70965824817, (9, 2, 66.778309409888, 0.018757952081), 0.075623570382, 0.016331279268, 7.557446808511, -0.000939603379, 0.999875687306, 6.682430857406, 0.001891741376, -0.000939603379, 7.5670995671, 0.00871315521, 1.001152779804, 6.671618171492, -0.008920944537, 0.00871315521), ('ctl', 5, 0.010615711253, 6.557655154725, (5, 0, 41.25, 0.011587078652), 0.04825286817, 0.010420442483, 7.557446808511, -0.000939603379, 0.999875687306, 6.680474081792, -6.5034237e-05, -0.000939603379, 7.55364806867, -0.00473834322, 0.99937310122, 6.666460508509, -0.01407860752, -0.00473834322), ('default', 3, 0.006369426752, 7.294620748892, (3, 0, 24.847826086957, 0.006979726429), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('e', 7, 0.014861995754, 6.072228327555, (7, 2, 50.192196209588, 0.01409893152), 0.062553366486, 0.013508704919, 7.608510638298, 0.050124226408, 1.006631604112, 6.681606143442, 0.001067027413, 0.050124226408, 7.568965517241, 0.010579105352, 1.001399651298, 6.668113963956, -0.012425152073, 0.010579105352), ('err', 3, 0.006369426752, 7.294620748892, (3, 0, 24.75, 0.006952247191), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('f', 6, 0.012738853503, 6.294620748892, (6, 0, 52.5, 0.014747191011), 0.055580874201, 0.012002961166, 7.557446808511, -0.000939603379, 0.999875687306, 6.68109215425, 0.000553038221, -0.000939603379, 7.552688172043, -0.005698239847, 0.999246103661, 6.667022364246, -0.013516751783, -0.005698239847), ('fig', 4, 0.008492569002, 6.879583249613, (4, 0, 33.59649122807, 0.009437216637), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.55460385439, -0.0037825575, 0.999499554893, 6.66652973132, -0.014009384709, -0.0037825575), ('float', 7, 0.014861995754, 6.072228327555, (7, 4, 39.966666666667, 0.01122659176), 0.062553366486, 0.013508704919, 7.574468085106, 0.016081673217, 1.002127659574, 6.681606143442, 0.001067027413, 0.016081673217, 7.620689655172, 0.062303243283, 1.008242929097, 6.668113963956, -0.012425152073, 0.062303243283), ('gazebo', 3, 0.006369426752, 7.294620748892, (3, 0, 25.904761904762, 0.007276618513), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('inertia', 4, 0.008492569002, 6.879583249613, (4, 0, 33.097826086957, 0.009297142159), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.55460385439, -0.0037825575, 0.999499554893, 6.66652973132, -0.014009384709, -0.0037825575), ('join', 3, 0.006369426752, 7.294620748892, (3, 2, 15.009523809524, 0.004216158373), 0.032205387295, 0.006954910634, 7.591489361702, 0.033102949813, 1.004379631843, 6.678655458446, -0.001883657583, 0.033102949813, 7.589743589744, 0.031357177854, 1.004148660328, 6.667384165276, -0.013154950753, 0.031357177854), ('k', 4, 0.008492569002, 6.879583249613, (4, 1, 29.166666666667, 0.008192883895), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.571734475375, 0.013348063485, 1.001765993793, 6.66652973132, -0.014009384709, 0.013348063485), ('key', 3, 0.006369426752, 7.294620748892, (3, 0, 24.880952380952, 0.006989031568), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('ki', 8, 0.016985138004, 5.879583249613, (8, 0, 66.450549450549, 0.018665884677), 0.069221512566, 0.014948723624, 7.557446808511, -0.000939603379, 0.999875687306, 6.682046156411, 0.001507040382, -0.000939603379, 7.550755939525, -0.007630472365, 0.998990462785, 6.669663659895, -0.010875456134, -0.007630472365), ('label', 4, 0.008492569002, 6.879583249613, (4, 1, 30.943722943723, 0.008692057007), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.571734475375, 0.013348063485, 1.001765993793, 6.66652973132, -0.014009384709, 0.013348063485), ('len', 8, 0.016985138004, 5.879583249613, (8, 2, 59.357692307692, 0.016673509075), 0.069221512566, 0.014948723624, 7.557446808511, -0.000939603379, 0.999875687306, 6.682046156411, 0.001507040382, -0.000939603379, 7.602591792657, 0.044205380767, 1.005848520882, 6.669663659895, -0.010875456134, 0.044205380767), ('math', 6, 0.012738853503, 6.294620748892, (6, 3, 41.446581196581, 0.011642298089), 0.055580874201, 0.012002961166, 7.574468085106, 0.016081673217, 1.002127659574, 6.68109215425, 0.000553038221, 0.016081673217, 7.552688172043, -0.005698239847, 0.999246103661, 6.667022364246, -0.013516751783, -0.005698239847), ('max', 8, 0.016985138004, 5.879583249613, (8, 0, 75.013210702341, 0.021071126602), 0.069221512566, 0.014948723624, 7.557446808511, -0.000939603379, 0.999875687306, 6.682046156411, 0.001507040382, -0.000939603379, 7.533477321814, -0.024909090075, 0.99670444342, 6.669663659895, -0.010875456134, -0.024909090075), ('name', 6, 0.012738853503, 6.294620748892, (6, 1, 47.348484848485, 0.013300136193), 0.055580874201, 0.012002961166, 7.557446808511, -0.000939603379, 0.999875687306, 6.68109215425, 0.000553038221, -0.000939603379, 7.569892473118, 0.011506061229, 1.001522290685, 6.667022364246, -0.013516751783, 0.011506061229), ('open', 3, 0.006369426752, 7.294620748892, (3, 1, 20.059523809524, 0.005634697699), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.57264957265, 0.01426316076, 1.001887064247, 6.667384165276, -0.013154950753, 0.01426316076), ('os', 5, 0.010615711253, 6.557655154725, (5, 3, 27.7, 0.007780898876), 0.04825286817, 0.010420442483, 7.557446808511, -0.000939603379, 0.999875687306, 6.680474081792, -6.5034237e-05, -0.000939603379, 7.587982832618, 0.029596420728, 1.003915706226, 6.666460508509, -0.01407860752, 0.029596420728), ('out', 3, 0.006369426752, 7.294620748892, (3, 0, 26.714285714286, 0.007504012841), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('out_dir', 4, 0.008492569002, 6.879583249613, (4, 3, 19.45, 0.005463483146), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.58886509636, 0.03047868447, 1.004032432693, 6.66652973132, -0.014009384709, 0.03047868447), ('p', 12, 0.025477707006, 5.294620748892, (9, 4, 76.2, 0.021404494382), 0.093501947624, 0.020192202127, 7.557446808511, -0.000939603379, 0.999875687306, 6.683359532279, 0.00282041625, -0.000939603379, 7.616557734205, 0.058171322315, 1.007696262025, 6.679539369755, -0.000999746274, 0.058171322315), ('path', 9, 0.019108280255, 5.70965824817, (9, 2, 64.771428571429, 0.018194221509), 0.075623570382, 0.016331279268, 7.557446808511, -0.000939603379, 0.999875687306, 6.682430857406, 0.001891741376, -0.000939603379, 7.584415584416, 0.026029172526, 1.003443747264, 6.671618171492, -0.008920944537, 0.026029172526), ('payload', 6, 0.012738853503, 6.294620748892, (6, 0, 50.214285714286, 0.014105136437), 0.055580874201, 0.012002961166, 7.557446808511, -0.000939603379, 0.999875687306, 6.68109215425, 0.000553038221, -0.000939603379, 7.535483870968, -0.022902540922, 0.996969916636, 6.667022364246, -0.013516751783, -0.022902540922), ('payload_kg', 5, 0.010615711253, 6.557655154725, (5, 0, 41.307692307692, 0.011603284356), 0.04825286817, 0.010420442483, 7.557446808511, -0.000939603379, 0.999875687306, 6.680474081792, -6.5034237e-05, -0.000939603379, 7.55364806867, -0.00473834322, 0.99937310122, 6.666460508509, -0.01407860752, -0.00473834322), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (3, 0, 24.75, 0.006952247191), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('q', 6, 0.012738853503, 6.294620748892, (6, 1, 46.68115942029, 0.01311268523), 0.055580874201, 0.012002961166, 7.557446808511, -0.000939603379, 0.999875687306, 6.68109215425, 0.000553038221, -0.000939603379, 7.552688172043, -0.005698239847, 0.999246103661, 6.667022364246, -0.013516751783, -0.005698239847), ('qd', 6, 0.012738853503, 6.294620748892, (6, 0, 50.973429951691, 0.0143183792), 0.055580874201, 0.012002961166, 7.557446808511, -0.000939603379, 0.999875687306, 6.68109215425, 0.000553038221, -0.000939603379, 7.552688172043, -0.005698239847, 0.999246103661, 6.667022364246, -0.013516751783, -0.005698239847), ('qdes', 3, 0.006369426752, 7.294620748892, (3, 0, 24.807692307692, 0.006968452895), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('qq', 4, 0.008492569002, 6.879583249613, (4, 1, 28.163210702341, 0.007911014242), 0.040497356543, 0.00874560188, 7.591489361702, 0.033102949813, 1.004379631843, 6.679698490352, -0.000840625677, 0.033102949813, 7.571734475375, 0.013348063485, 1.001765993793, 6.66652973132, -0.014009384709, 0.013348063485), ('r', 18, 0.03821656051, 4.70965824817, (13, 11, 96.477272727273, 0.027100357508), 0.124757439597, 0.026941978229, 7.557446808511, -0.000939603379, 0.999875687306, 6.684648850409, 0.00410973438, -0.000939603379, 7.699779249448, 0.141392837559, 1.018706749014, 6.70263625353, 0.022097137501, 0.141392837559), ('rows', 18, 0.03821656051, 4.70965824817, (17, 6, 121.319154758285, 0.034078414258), 0.124757439597, 0.026941978229, 7.557446808511, -0.000939603379, 0.999875687306, 6.684648850409, 0.00410973438, -0.000939603379, 7.629139072848, 0.070752660958, 1.009360815537, 6.70263625353, 0.022097137501, 0.070752660958), ('run_step', 3, 0.006369426752, 7.294620748892, (3, 0, 25.011904761905, 0.007025815944), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('series', 3, 0.006369426752, 7.294620748892, (3, 0, 24.833333333333, 0.006975655431), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('sqrt', 3, 0.006369426752, 7.294620748892, (3, 2, 18.974358974359, 0.005329876116), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('ss', 3, 0.006369426752, 7.294620748892, (3, 0, 24.963210702341, 0.007012137838), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.555555555556, -0.002830856334, 0.999625468165, 6.667384165276, -0.013154950753, -0.002830856334), ('stats', 4, 0.008492569002, 6.879583249613, (4, 1, 30.65, 0.008609550562), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.58886509636, 0.03047868447, 1.004032432693, 6.66652973132, -0.014009384709, 0.03047868447), ('sum', 7, 0.014861995754, 6.072228327555, (7, 3, 50.115384615385, 0.014077355229), 0.062553366486, 0.013508704919, 7.557446808511, -0.000939603379, 0.999875687306, 6.681606143442, 0.001067027413, -0.000939603379, 7.586206896552, 0.027820484662, 1.003680743898, 6.668113963956, -0.012425152073, 0.027820484662), ('t', 9, 0.019108280255, 5.70965824817, (9, 1, 71.703344481605, 0.020141388899), 0.075623570382, 0.016331279268, 7.557446808511, -0.000939603379, 0.999875687306, 6.682430857406, 0.001891741376, -0.000939603379, 7.5670995671, 0.00871315521, 1.001152779804, 6.671618171492, -0.008920944537, 0.00871315521), ('tau', 8, 0.016985138004, 5.879583249613, (7, 2, 64.322222222222, 0.01806803995), 0.069221512566, 0.014948723624, 7.557446808511, -0.000939603379, 0.999875687306, 6.682046156411, 0.001507040382, -0.000939603379, 7.550755939525, -0.007630472365, 0.998990462785, 6.669663659895, -0.010875456134, -0.007630472365), ('taus', 4, 0.008492569002, 6.879583249613, (4, 0, 34.75, 0.009761235955), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.55460385439, -0.0037825575, 0.999499554893, 6.66652973132, -0.014009384709, -0.0037825575), ('tip', 3, 0.006369426752, 7.294620748892, (3, 1, 19.05, 0.005351123596), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.57264957265, 0.01426316076, 1.001887064247, 6.667384165276, -0.013154950753, 0.01426316076), ('track', 4, 0.008492569002, 6.879583249613, (4, 0, 33.75, 0.009480337079), 0.040497356543, 0.00874560188, 7.557446808511, -0.000939603379, 0.999875687306, 6.679698490352, -0.000840625677, -0.000939603379, 7.55460385439, -0.0037825575, 0.999499554893, 6.66652973132, -0.014009384709, -0.0037825575), ('w', 3, 0.006369426752, 7.294620748892, (3, 1, 21.333333333333, 0.005992509363), 0.032205387295, 0.006954910634, 7.557446808511, -0.000939603379, 0.999875687306, 6.678655458446, -0.001883657583, -0.000939603379, 7.57264957265, 0.01426316076, 1.001887064247, 6.667384165276, -0.013154950753, 0.01426316076), ('x', 18, 0.03821656051, 4.70965824817, (13, 9, 108.383333333333, 0.030444756554), 0.124757439597, 0.026941978229, 7.557446808511, -0.000939603379, 0.999875687306, 6.684648850409, 0.00410973438, -0.000939603379, 7.664459161148, 0.106072749258, 1.014033782275, 6.70263625353, 0.022097137501, 0.106072749258)], (63, (0.010649828053, -0.002830856334, -0.024909090075, 0.141392837559), (0.00122182857, -0.000939603379, -0.017960879975, 0.050124226408)), ((0, 3, 35, 3, 20, 2), ([], ['ax', 'max', 'payload'], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'abs', 'ap', 'bench', 'c', 'ctl', 'default', 'err', 'f', 'fig', 'gazebo', 'inertia', 'key', 'ki', 'math', 'out', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'run_step', 'series', 'sqrt', 'ss', 'tau', 'taus', 'track'], ['axes', 'col', 't'], ['_', 'args', 'e', 'float', 'join', 'k', 'label', 'len', 'name', 'open', 'os', 'out_dir', 'p', 'path', 'qq', 'rows', 'stats', 'sum', 'tip', 'w'], ['r', 'x']), [('r', 18, 4.70965824817, 96.477272727273, 0.141392837559, -0.000939603379), ('rows', 18, 4.70965824817, 121.319154758285, 0.070752660958, -0.000939603379), ('x', 18, 4.70965824817, 108.383333333333, 0.106072749258, -0.000939603379), ('_', 15, 4.972692654004, 101.069620958751, 0.05564867583, -0.000939603379), ('p', 12, 5.294620748892, 76.2, 0.058171322315, -0.000939603379), ('axes', 9, 5.70965824817, 66.778309409888, 0.00871315521, -0.000939603379), ('col', 9, 5.70965824817, 66.778309409888, 0.00871315521, -0.000939603379), ('path', 9, 5.70965824817, 64.771428571429, 0.026029172526, -0.000939603379), ('t', 9, 5.70965824817, 71.703344481605, 0.00871315521, -0.000939603379), ('ki', 8, 5.879583249613, 66.450549450549, -0.007630472365, -0.000939603379)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 24.75, -0.002830856334, -0.000939603379), ('KD', 3, 7.294620748892, 21.833333333333, -0.002830856334, -0.000939603379), ('KI_PID', 3, 7.294620748892, 21.833333333333, -0.002830856334, -0.000939603379), ('KP', 3, 7.294620748892, 21.833333333333, -0.002830856334, -0.000939603379), ('T_END', 3, 7.294620748892, 24.807692307692, -0.002830856334, -0.000939603379), ('abs', 3, 7.294620748892, 25.397826086957, -0.002830856334, -0.000939603379), ('ax', 3, 7.294620748892, 25.263157894737, -0.019924873428, -0.017960879975), ('c', 3, 7.294620748892, 25.333333333333, -0.002830856334, -0.000939603379), ('default', 3, 7.294620748892, 24.847826086957, -0.002830856334, -0.000939603379), ('err', 3, 7.294620748892, 24.75, -0.002830856334, -0.000939603379)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-lzf inventory")
 if any("identifier-lzf" in t for t in md_texts): p.append("md identifier-lzf anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lzf"]))
if __name__=="__main__": unittest.main()
