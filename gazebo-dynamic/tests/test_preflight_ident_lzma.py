import ast,collections,math,os,unittest
# Distinct case-sensitively; LZMA-model token-sequence profile.
# Prefix rule: token crossing k counted in first prefix >= its end position; header/end labelled separately.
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
 Blz0,def_header,def_payload,zs_seqs,zs_charges,lz4_split,lzdec_ok,def_syms,lz_tokens,zs_literals,lz4_lit_charge=lzma(x)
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
 for (start,kind,val,ell,charge),(ch,rep_idx) in zip(zs_seqs,zs_charges):
  if kind=="lit": alloc[start]=ch
  else:
   for j in range(start,start+ell): alloc[j]=ch/ell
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
 _lo=lzma(x,min_match=N+1) if N else lzma(x)
 lit_only=_lo[0]
 stored=def_header+8+8*N
 rep_count=sum(1 for ch,r in zs_charges if r>=0)
 exp_count=len(matches)-rep_count
 rep_dist=[sum(1 for ch,r in zs_charges if r==i) for i in range(4)]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  def_header,def_payload,def_header/Blz0 if Blz0 else 0.0,
  def_payload/Blz0 if Blz0 else 0.0,def_payload/N if N else 0.0,
  lz4_split[0],lz4_split[1],lz4_split[2],
  lz4_split[0]/Blz0 if Blz0 else 0.0,lz4_split[1]/Blz0 if Blz0 else 0.0,
  lz4_split[2]/Blz0 if Blz0 else 0.0,
  len(zs_seqs),len(lits),len(matches),rep_count,exp_count,
  len(zs_literals),covered_match,
  rep_dist[0],rep_dist[1],rep_dist[2],rep_dist[3],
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
  Blzo0/N if N else 0.0))
 totals=(Blzo0,Bsnap0,Blz40,Bzstd0,Bbrot0,Bdef0,Blzss0,Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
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
 dist=(dist_counts([t[3] for t in matches]),
  dist_counts([t[2] for t in matches]),
  stats([t[3] for t in matches]),
  stats([t[2] for t in matches]),
  top_lit(),top_lit(False),lzdec_ok)
 cum=0; tok_rows=[]
 for idx,((start,kind,val,ell,charge),(ch,rep_idx)) in enumerate(zip(zs_seqs,zs_charges)):
  cum+=ch
  tok_rows.append((idx+1,kind,start+1,ell,val if kind=="match" else 0,rep_idx,ch,cum))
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
  out=lzma(seq,**kw)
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
 fulls=[var_row(x,W=256),var_row(x,W=1024),var_row(x,W=65536),
  var_row(x,Lmax=16),var_row(x,Lmax=64),var_row(x,Lmax=128),
  var_row(x,min_match=3),var_row(x,min_match=4),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),
  var_row(x,ring_size=0),var_row(x,ring_size=1),
  var_row(x,ring_size=2),var_row(x,ring_size=8),
  var_row(x,lit_huffman=True),var_row(x,header_excluded=True),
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
  out=lzma(seq2); B2=out[0]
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
 ent_comps=[(Blzo0/N)*math.log(2),(Bsnap0/N)*math.log(2),(Blz40/N)*math.log(2),(Bzstd0/N)*math.log(2),(Bbrot0/N)*math.log(2),(Bdef0/N)*math.log(2),(Blzss0/N)*math.log(2),(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=lzma(seq2); B2=out[0]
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 6332, 8.818941504178, 2.073857701672, 1.307462110538, 0.764840519615, 1489.029829800603, 136, 6196, 0.021478205938, 0.978521794062, 8.629526462396, 4290, 51, 1855, 0.677511054959, 0.008054327227, 0.292956411876, 524, 429, 95, 9, 86, 429, 289, 4, 3, 2, 0, 5744, -588, 7316, 984, 5888, -444, 5744, -588, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605, 6.770194986072, 4849, 6.898328690808, 28, 6.782729805014, 8.532033426184, 8.994428969359, 9.545961002786, 8.392757660167, 7.505571030641, 7.25069637883, 7.505571030641, 7.465181058496, 10.99721448468, 7.774373259053, 7.598885793872, 7.398328690808, 7.509749303621), [(940, 1.174332344214, -940), (1020, 1.192018072289, -1020), (876, 1.160557184751, -876), (750, 1.134360444285, -750), (-1564, 0.801925025329, 1564), (972, 1.181343283582, -972), (943, 1.174986082761, -943), (1126, 1.216288897426, -1126), (943, 1.174986082761, -943), (306, 1.050779953535, -306), (206, 1.033627162912, -206), (-126, 0.980489315578, 126), (-522, 0.923840093376, 522), (1462, 1.300205338809, -1462), (1379, 1.278417120937, -1379), (1462.0, 1.300205338809, -1462.0), (1136, 1.218629715166, -1136), (588, 1.102367688022, -588), (588, 1.102367688022, -588), (1489.029829800603, 1.307462110538, -1489.029829800603), (1487.029829800603, 1.306922391173, -1487.029829800603), (1471, 1.302612631146, -1471), (1460, 1.299671592775, -1460), (-269.417244099215, 0.959187969168, 269.417244099215), (680, 1.120311394197, -680), (1413.755493535626, 1.287451242344, -1413.755493535626), (1475.230876850457, 1.30374737597, -1475.230876850457), (1855.442640524726, 1.414479809266, -1855.442640524726), (68, 1.010855683269, -68)], ([(2, 54, 0.568421052632), (3, 19, 0.2), (4, 10, 0.105263157895), (5, 7, 0.073684210526), (6, 2, 0.021052631579), (8, 1, 0.010526315789), (13, 1, 0.010526315789), (16, 1, 0.010526315789)], [(1, 3, 0.031578947368), (2, 3, 0.031578947368), (3, 5, 0.052631578947), (4, 6, 0.063157894737), (5, 5, 0.052631578947), (6, 3, 0.031578947368), (7, 3, 0.031578947368), (8, 4, 0.042105263158), (9, 3, 0.031578947368), (10, 3, 0.031578947368), (11, 1, 0.010526315789), (12, 1, 0.010526315789), (13, 2, 0.021052631579), (14, 2, 0.021052631579), (16, 1, 0.010526315789), (17, 2, 0.021052631579), (18, 1, 0.010526315789), (22, 2, 0.021052631579), (25, 1, 0.010526315789), (26, 1, 0.010526315789), (27, 1, 0.010526315789), (28, 1, 0.010526315789), (31, 1, 0.010526315789), (32, 2, 0.021052631579), (35, 1, 0.010526315789), (41, 1, 0.010526315789), (45, 1, 0.010526315789), (49, 1, 0.010526315789), (61, 2, 0.021052631579), (67, 1, 0.010526315789), (77, 1, 0.010526315789), (81, 1, 0.010526315789), (83, 1, 0.010526315789), (84, 1, 0.010526315789), (94, 1, 0.010526315789), (98, 1, 0.010526315789), (101, 1, 0.010526315789), (104, 1, 0.010526315789), (105, 1, 0.010526315789), (111, 1, 0.010526315789), (116, 1, 0.010526315789), (117, 1, 0.010526315789), (130, 2, 0.021052631579), (139, 1, 0.010526315789), (155, 2, 0.021052631579), (159, 1, 0.010526315789), (163, 1, 0.010526315789), (175, 2, 0.021052631579), (269, 1, 0.010526315789), (276, 1, 0.010526315789), (325, 1, 0.010526315789), (351, 1, 0.010526315789), (358, 1, 0.010526315789), (386, 1, 0.010526315789), (424, 1, 0.010526315789), (434, 1, 0.010526315789), (435, 1, 0.010526315789), (600, 1, 0.010526315789)], (3.042105263158, 2.0, 2.061761073879, 2, 16), (77.473684210526, 18.0, 119.730824602985, 1, 600), [('str', 15), ('checks', 11), ('root', 10), ('FAIL', 8), ('WARN', 8), ('group', 8), ('name', 8), ('PASS', 7), ('detail', 7), ('Path', 6)], [('ArgumentParser', 1), ('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('OSError', 1), ('ParseError', 1), ('SystemExit', 1), ('TimeoutExpired', 1), ('X_OK', 1), ('__class__', 1)], True), [(1, 'lit', 1, 1, 0, -1, 10, 10), (2, 'lit', 2, 1, 0, -1, 10, 20), (3, 'lit', 3, 1, 0, -1, 10, 30), (4, 'lit', 4, 1, 0, -1, 10, 40), (5, 'lit', 5, 1, 0, -1, 10, 50), (6, 'lit', 6, 1, 0, -1, 10, 60), (7, 'lit', 7, 1, 0, -1, 10, 70), (8, 'lit', 8, 1, 0, -1, 10, 80), (9, 'lit', 9, 1, 0, -1, 10, 90), (10, 'lit', 10, 1, 0, -1, 10, 100)], [(515, 'match', 706, 2, 27, -1, 21, 6084), (516, 'lit', 708, 1, 0, -1, 10, 6094), (517, 'lit', 709, 1, 0, -1, 10, 6104), (518, 'match', 710, 2, 163, -1, 21, 6125), (519, 'lit', 712, 1, 0, -1, 10, 6135), (520, 'match', 713, 2, 22, -1, 21, 6156), (521, 'lit', 715, 1, 0, -1, 10, 6166), (522, 'lit', 716, 1, 0, -1, 10, 6176), (523, 'lit', 717, 1, 0, -1, 10, 6186), (524, 'lit', 718, 1, 0, -1, 10, 6196)], (), (), [(1, 1, 10, 10.0, 146.0, 0.0, 0.0), (2, 2, 20, 10.0, 78.0, 0.0, 1.0), (4, 4, 40, 10.0, 44.0, 0.0, 1.0), (8, 8, 80, 10.0, 27.0, 0.0, 1.0), (16, 16, 160, 10.0, 18.5, 0.0, 1.0), (32, 31, 310, 9.6875, 13.9375, -0.3125, 0.96875), (64, 50, 544, 8.5, 10.625, -1.1875, 0.877419354839), (128, 103, 1111, 8.6796875, 9.7421875, 0.1796875, 1.021139705882), (256, 193, 2180, 8.515625, 9.046875, -0.1640625, 0.981098109811), (718, 524, 6196, 8.629526462396, 8.818941504178, 0.113901462396, 1.013375584575)], [(8.864902506964, 136, 6229, 537, 449, 88, 0.045961002786, 1.0052116235, 1), (8.818941504178, 136, 6196, 524, 429, 95, 0.0, 1.0, 1), (8.818941504178, 136, 6196, 524, 429, 95, 0.0, 1.0, 1), (8.818941504178, 136, 6196, 524, 429, 95, 0.0, 1.0, 1), (8.818941504178, 136, 6196, 524, 429, 95, 0.0, 1.0, 1), (8.818941504178, 136, 6196, 524, 429, 95, 0.0, 1.0, 1), (8.827298050139, 136, 6202, 573, 531, 42, 0.008356545961, 1.000947567909, 1), (9.048746518106, 136, 6361, 610, 587, 23, 0.229805013928, 1.026058117498, 1), (8.845403899721, 136, 6215, 527, 433, 94, 0.026462395543, 1.003000631712, 1), (8.784122562674, 136, 6171, 524, 433, 91, -0.034818941504, 0.996051800379, 1), (8.908077994429, 136, 6260, 524, 429, 95, 0.089136490251, 1.01010739103, 1), (9.019498607242, 136, 6340, 524, 429, 95, 0.200557103064, 1.022741629817, 1), (8.930362116992, 136, 6276, 524, 429, 95, 0.111420612813, 1.012634238787, 1), (8.863509749304, 136, 6228, 524, 429, 95, 0.044568245125, 1.005053695515, 1), (8.707520891365, 136, 6116, 524, 429, 95, -0.111420612813, 0.987365761213, 1), (8.275766016713, 136, 5806, 524, 429, 95, -0.543175487465, 0.938408085913, 1), (8.629526462396, 0, 6196, 524, 429, 95, -0.189415041783, 0.978521794062, 1), (8.807799442897, 136, 6188, 518, 417, 101, -0.011142061281, 0.998736576121, 1), (8.809192200557, 136, 6189, 511, 405, 106, -0.009749303621, 0.998894504106, 1), (8.785819793205, 136, 5812, 479, 381, 98, -0.033121710973, 0.996244253241, 1), (8.809192200557, 136, 6189, 511, 405, 106, -0.009749303621, 0.998894504106, 1), (6.933147632312, 136, 4842, 402, 310, 92, -1.885793871866, 0.786165508528, 1), (8.094707520891, 136, 5676, 459, 340, 119, -0.724233983287, 0.917877447884, 1), (8.683844011142, 136, 6099, 497, 377, 120, -0.135097493036, 0.984680985471, 1), (8.428969359331, 136, 2890, 273, 234, 39, -0.389972144847, 0.955780164245, 1), (8.534818941504, 136, 2928, 278, 236, 42, -0.284122562674, 0.967782691093, 1), (9.896935933148, 136, 3417, 308, 277, 31, 1.077994428969, 1.122236260265, 1), (9.562674094708, 136, 3297, 295, 259, 36, 0.743732590529, 1.084333543904, 1)], 0.6107434329284556, [], [(8.817294281729, -0.001647222449, 0.999813217669), (8.903820816864, 0.084879312686, 1.009624659903)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (5.205361556517, 5.128130672889, 5.267146263419, 5.388784905133, 7.622688214069, 5.174469203066, 5.202465398381, 5.025799752082, 5.202465398381, 5.817416309268, 5.913954913803, 6.234463080858, 6.616755954816, 4.701430040845, 4.781557082609, 19.408121055678, 4.692741566437, 3361.070678535174, 4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.764665501115, 1.113366345549, -1.309192200557, 0.851547694251, 13.158124811565), (0.653244888302, 1.09684755704, -1.42061281337, 0.838913455464, 11.240833750518), (0.853801991366, 1.126581376357, -1.220055710306, 0.861655085281, 14.691957660403), (1.029289456547, 1.15259846826, -1.044568245125, 0.881554011371, 17.711691081553), (4.252130682174, 1.630404425901, 2.178272980501, 1.246999368288, 73.169335022357), (0.72009725599, 1.106758830146, -1.353760445682, 0.846493998737, 12.391208387146), (0.760487228135, 1.11274689098, -1.313370473538, 0.851073910297, 13.086226396776), (0.505612576324, 1.074960162265, -1.568245125348, 0.822173089071, 8.700423094629), (0.760487228135, 1.11274689098, -1.313370473538, 0.851073910297, 13.086226396776), (1.647673857661, 1.244277744488, -0.426183844011, 0.951674036639, 28.352656470368), (1.786949623678, 1.264926230125, -0.286908077994, 0.967466835123, 30.749270296677), (2.249345166853, 1.33347920244, 0.175487465181, 1.01989892609, 38.706028200025), (2.800877200279, 1.415247205563, 0.727019498607, 1.082438408086, 48.196618952211), (0.037646002508, 1.005581250524, -2.036211699164, 0.769109286166, 0.647800638229), (0.153244888302, 1.022719493603, -1.92061281337, 0.782217308907, 2.636990114066), (21.254916197494, 4.151171552472, 19.181058495822, 3.174984207202, 365.74795093823), (0.025111183566, 1.003722886817, -2.048746518106, 0.767687934302, 0.432105393861), (4842.254916197494, 718.893959211947, 4840.181058495822, 549.839229311434, 83324.00829360238), (0.040431517828, 1.005994220237, -2.033426183844, 0.769425142135, 0.695732914755), (598.254916197494, 89.69495675876, 596.181058495822, 68.602337334176, 10294.583507403117), (2.449090632172, 1.363092691489, 0.3752329305, 1.042548522441, 42.143185701419), (24.254916197494, 4.595939933093, 22.181058495822, 3.515161086545, 417.371012756938), (1.126782492759, 1.167052408206, -0.947075208914, 0.89260897031, 19.38932075997), (-5.870431991921, 0.129672489801, -7.944289693593, 0.099178774479, -101.016557873823), (0.104838908447, 1.015543010512, -1.969018793225, 0.776728443851, 1.804035150589), (0.019218597424, 1.002849274818, -2.054639104249, 0.767019760447, 0.330707614289), (-4.94424814791, 0.266984919287, -7.018105849582, 0.204200884397, -85.079075928864), (-0.510324248919, 0.924341303405, -2.584181950592, 0.706973682798, -8.781500083184), (-5.945361966623, 0.118563661965, -8.019219668295, 0.090682292824, -102.305929445858), (1.979150180781, 1.293421140305, -0.094707520891, 0.989260897031, 34.056597376985), (-1.472593310173, 0.781679019373, -3.546451011845, 0.597859787349, -25.339925161621), (0.037646002508, 1.005581250524, -2.036211699164, 0.769109286166, 0.647800638229), (-6.707437799998, 0.005581250524, -8.78129550167, 0.004268766551, -115.419492064818), (0.491684999722, 1.072895313701, -1.58217270195, 0.820593809223, 8.460761711998), (1.254916197494, 1.186049014992, -0.818941504178, 0.907138344915, 21.594205480175), (0.0, 1.0, -2.073857701672, 0.764840519615, 0.0), (0.00278551532, 1.000412969713, -2.071072186352, 0.765156375584, 0.047932276526), (0.435776669888, 1.06460656126, -1.638081031784, 0.814254235499, 7.498708656262), (-0.424755749412, 0.937027357725, -2.498613451084, 0.716676491175, -7.30906410325), (0.117028987895, 1.017350264477, -1.956828713777, 0.778110704913, 2.013798225568), (-0.149010983907, 0.977908208664, -2.222868685579, 0.74794382245, -2.564134411302), (0.152263316386, 1.022573969552, -1.921594385286, 0.782106006217, 2.620099531505), (0.121880812774, 1.018069577242, -1.951976888899, 0.778660864462, 2.097286910775), (0.0, 1.0, -2.073857701672, 0.764840519615, 0.0), (0.118854667432, 1.017620932654, -1.955003034241, 0.778317722902, 2.045213948088), (-0.288570643003, 0.957217634139, -2.362428344675, 0.732118832679, -4.965633380939), (0.228275469108, 1.03384323691, -1.845582232565, 0.790725198518, 3.928092884478), (-0.15750412887, 0.976649047887, -2.231361830542, 0.746980765267, -2.71028179379), (0.092653593457, 1.013736462907, -1.981204108215, 0.775346723042, 1.594354060915), (-0.014538473218, 0.99784458227, -2.088396174891, 0.763191968798, -0.250173500568), (-0.146929002471, 0.978216875168, -2.220786704143, 0.748179903099, -2.528308325846), (0.212411400053, 1.031491291476, -1.861446301619, 0.78892633535, 3.655108945308), (0.172801912976, 1.025618942334, -1.901055788697, 0.784434924781, 2.973521278643), (0.158849406816, 1.023550397811, -1.915008294856, 0.782852818113, 2.733430915973), (0.19707867481, 1.029218121017, -1.876779026862, 0.787187722475, 3.391268204292), (0.170808028319, 1.025323336718, -1.903049673353, 0.784208833628, 2.939211135014), (0.290845648221, 1.043119649323, -1.783012053451, 0.797820174609, 5.004780959279), (-6.686970240576, 0.008615691611, -8.760827942249, 0.006589630048, -115.067292703047), (0.232103237456, 1.03441072702, -1.841754464216, 0.791159237949, 3.99395992518), (-6.722930859202, 0.003284309573, -8.796788560875, 0.00251197304, -115.686091782503), (-5.324541704921, 0.210604069449, -7.398399406593, 0.161078525911, -91.623048529806), (-0.719959631908, 0.893261573468, -2.79381733358, 0.683202646003, -12.388840194979), (-6.658682846018, 0.012809471167, -8.73254054769, 0.009797202583, -114.580532063726)], [(82.884477207213, 1.772681749895, -261.459406209529, 0.4210536133), (82.131415982723, 1.765661416482, -262.212467434018, 0.41938611898), (83.17769237595, 1.775415217214, -261.166191040791, 0.421702876086), (200.55717355848, 2.869672983902, -143.786709858261, 0.681614835225), (144.275553475717, 2.344993548647, -200.068329941024, 0.556991127641), (66.731415982723, 1.622096549461, -277.612467434018, 0.385286086074), (66.731415982723, 1.622096549461, -277.612467434018, 0.385286086074), (106.674312918656, 1.994459970698, -237.669570498085, 0.473731157493), (98.764746985081, 1.920723880994, -245.57913643166, 0.45621710174), (89.051457875514, 1.830172773243, -255.292425541227, 0.434709083671), (76.208520857169, 1.710445854724, -268.135362559572, 0.40627112426), (-81.114733810244, 0.243816495264, -425.458617226985, 0.05791215277), (-100.81228135932, 0.060188196918, -445.156164776061, 0.014296112538), (-107.027636942068, 0.002246203559, -451.371520358809, 0.000533526181)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.066171723693, 0.066171723693, 10.0, 390.268292682927, 10.0), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.153015386271, 0.219187109963, 9.674319727891, 256.142857142857, 9.674319727891), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.117010974822, 0.336198084786, 9.666666666667, 326.52, 9.666666666667), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.100599228617, 0.436797313403, 8.657122507123, 248.333333333333, 8.657122507123), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.050404727616, 0.487202041019, 7.807692307692, 358.625, 7.807692307692), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.036058209598, 0.523260250617, 7.447222222222, 442.8, 7.447222222222), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.054042310175, 0.577302560792, 7.972527472527, 340.666666666667, 7.972527472527), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.037147622122, 0.614450182914, 9.590277777778, 178.333333333333, 9.590277777778), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.011329890252, 0.625780073165, 7.8, 101.0, 7.8), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.070728426942, 0.696508500108, 8.764666666667, 271.6, 8.764666666667), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.303491499892, 1.0, 7.934317862166, 40.083333333333, 7.934317862166)], [('Check', 33, 0.045961002786, 4.443445914465, (33, 28, 227.6, 0.035944409349), 0.14155814241, 0.030277641617, 8.817294281729, -0.001647222449, 0.999813217669, 6.748264499571, 0.003180697065, -0.001647222449, 9.157664233577, 0.338722729398, 1.038408547016, 6.788085771794, 0.043001969288, 0.338722729398), ('FAIL', 19, 0.026462395543, 5.239912520379, (18, 11, 156.2, 0.024668351232), 0.096112230094, 0.020557289099, 8.829846582985, 0.010905078806, 1.001236551892, 6.747130562041, 0.002046759535, 0.010905078806, 8.919885550787, 0.100944046609, 1.011446276921, 6.747305510425, 0.002221707919, 0.100944046609), ('Optional', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('PASS', 13, 0.018105849582, 5.787400315682, (13, 6, 110.833333333333, 0.017503684986), 0.072631981547, 0.015535136798, 8.829846582985, 0.010905078806, 1.001236551892, 6.746341431773, 0.001257629266, 0.010905078806, 8.824113475177, 0.005171970999, 1.000586461652, 6.736382627783, -0.008701174723, 0.005171970999), ('Path', 12, 0.016713091922, 5.902877533102, (12, 6, 110.0, 0.017372078332), 0.068382667174, 0.014626257835, 8.817294281729, -0.001647222449, 0.999813217669, 6.746173559913, 0.001089757407, -0.001647222449, 8.804532577904, -0.014408926275, 0.998366138808, 6.735083262681, -0.010000539825, -0.014408926275), ('WARN', 14, 0.019498607242, 5.680485111765, (14, 6, 114.033333333333, 0.018009054538), 0.076774054808, 0.016421078134, 8.828451882845, 0.009510378667, 1.001078403645, 6.746496363775, 0.001412561269, 0.009510378667, 8.863636363636, 0.044694859458, 1.005068052604, 6.737846384011, -0.007237418495, 0.044694859458), ('action', 4, 0.005571030641, 7.487840033823, (2, 3, 11.846153846154, 0.001870839205), 0.028914625114, 0.006184502296, 8.839609483961, 0.020667979783, 1.002343589622, 6.74377371374, -0.001310088766, 0.020667979783, 8.854341736695, 0.035400232516, 1.004014113542, 6.732862933377, -0.012220869129, 0.035400232516), ('add_argument', 5, 0.006963788301, 7.165911938936, (3, 4, 22.346153846154, 0.003529083046), 0.03458935694, 0.007398261487, 8.838214783821, 0.019273279643, 1.002185441375, 6.74428212096, -0.000801681546, 0.019273279643, 8.837307152875, 0.018365648697, 1.00208252302, 6.732050926176, -0.01303287633, 0.018365648697), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (4, 1, 34.6, 0.005464308275), 0.028914625114, 0.006184502296, 8.829846582985, 0.010905078806, 1.001236551892, 6.74377371374, -0.001310088766, 0.010905078806, 8.826330532213, 0.007389028035, 1.000837858833, 6.732862933377, -0.012220869129, 0.007389028035), ('append', 22, 0.030640668524, 5.028408415186, (22, 19, 139.833333333333, 0.022083596547), 0.106795816915, 0.022842384166, 8.831241283124, 0.012299778946, 1.001394700139, 6.747433012532, 0.002349210026, 0.012299778946, 8.988505747126, 0.169564242948, 1.019227278338, 6.754449992292, 0.009366189786, 0.169564242948), ('arg', 3, 0.004178272981, 7.902877533102, (3, 1, 22.5, 0.003553379659), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('args', 7, 0.009749303621, 6.680485111765, (7, 2, 71.0, 0.011212886924), 0.045144729721, 0.009655933062, 8.817294281729, -0.001647222449, 0.999813217669, 6.745024197634, -5.9604872e-05, -0.001647222449, 8.777777777778, -0.0411637264, 0.99533235067, 6.731585511038, -0.013498291468, -0.0411637264), ('argv', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('attrib', 3, 0.004178272981, 7.902877533102, (3, 2, 31.0, 0.00489576753), 0.022887983066, 0.004895473597, 8.81589958159, -0.003041922588, 0.999655069422, 6.74308999687, -0.001993805636, -0.003041922588, 8.811188811189, -0.007752692989, 0.999120904364, 6.734185324556, -0.01089847795, -0.007752692989), ('b', 7, 0.009749303621, 6.680485111765, (6, 5, 42.416666666667, 0.00669877869), 0.045144729721, 0.009655933062, 8.852161785216, 0.033220281038, 1.003766923845, 6.745024197634, -5.9604872e-05, 0.033220281038, 8.895921237693, 0.076979733515, 1.008728908507, 6.731585511038, -0.013498291468, 0.076979733515), ('base', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.839609483961, 0.020667979783, 1.002343589622, 6.74308999687, -0.001993805636, 0.020667979783, 8.836363636364, 0.017422132185, 1.001975535519, 6.734185324556, -0.01089847795, 0.017422132185), ('bool', 4, 0.005571030641, 7.487840033823, (4, 1, 34.6, 0.005464308275), 0.028914625114, 0.006184502296, 8.843793584379, 0.024852080201, 1.002818034363, 6.74377371374, -0.001310088766, 0.024852080201, 8.824929971989, 0.005988467811, 1.000679046097, 6.732862933377, -0.012220869129, 0.005988467811), ('c', 6, 0.008356545961, 6.902877533102, (5, 3, 43.5, 0.00686986734), 0.039983649859, 0.008552038056, 8.861924686192, 0.042983182014, 1.004873961574, 6.744687273059, -0.000396529447, 0.042983182014, 8.835674157303, 0.016732653125, 1.001897353908, 6.731647477201, -0.013436325305, 0.016732653125), ('cand', 4, 0.005571030641, 7.487840033823, (4, 1, 32.5, 0.005132659507), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.833333333333, 0.014391829155, 1.00163192251, 6.732862933377, -0.012220869129, 0.014391829155), ('candidates', 4, 0.005571030641, 7.487840033823, (4, 0, 40, 0.006317119394), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.787114845938, -0.03182665824, 0.99639110224, 6.732862933377, -0.012220869129, -0.03182665824), ('check', 10, 0.013927576602, 6.165911938936, (10, 4, 94.0, 0.014845230575), 0.059524853427, 0.012731674411, 8.838214783821, 0.019273279643, 1.002185441375, 6.745788837085, 0.000705034578, 0.019273279643, 8.806497175141, -0.012444329037, 0.998588908994, 6.733029712319, -0.012054090187, -0.012444329037), ('checks', 43, 0.059888579387, 4.061575279121, (41, 32, 307.466666666667, 0.048557591072), 0.168602488154, 0.03606211289, 8.843793584379, 0.024852080201, 1.002818034363, 6.748804313737, 0.003720511231, 0.024852080201, 9.139259259259, 0.320317755081, 1.036321564774, 6.826936892481, 0.081853089975, 0.320317755081), ('colour', 7, 0.009749303621, 6.680485111765, (7, 3, 68.333333333333, 0.010791745631), 0.045144729721, 0.009655933062, 8.817294281729, -0.001647222449, 0.999813217669, 6.745024197634, -5.9604872e-05, -0.001647222449, 8.817158931083, -0.001782573095, 0.999797869949, 6.731585511038, -0.013498291468, -0.001782573095), ('counts', 10, 0.013927576602, 6.165911938936, (9, 6, 85.0, 0.013423878711), 0.059524853427, 0.012731674411, 8.831241283124, 0.012299778946, 1.001394700139, 6.745788837085, 0.000705034578, 0.012299778946, 8.799435028249, -0.01950647593, 0.997788115964, 6.733029712319, -0.012054090187, -0.01950647593), ('detail', 10, 0.013927576602, 6.165911938936, (10, 3, 93.5, 0.014766266582), 0.059524853427, 0.012731674411, 8.818688981869, -0.000252522309, 0.999971365916, 6.745788837085, 0.000705034578, -0.000252522309, 8.824858757062, 0.005917252884, 1.000670970873, 6.733029712319, -0.012054090187, 0.005917252884), ('diffuse', 4, 0.005571030641, 7.487840033823, (4, 1, 40.5, 0.006396083386), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.810924369748, -0.00801713443, 0.999090918743, 6.732862933377, -0.012220869129, -0.00801713443), ('exc', 4, 0.005571030641, 7.487840033823, (4, 0, 40, 0.006317119394), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.820728291317, 0.001786787138, 1.000202607891, 6.732862933377, -0.012220869129, 0.001786787138), ('expected', 5, 0.006963788301, 7.165911938936, (5, 2, 42.5, 0.006711939356), 0.03458935694, 0.007398261487, 8.817294281729, -0.001647222449, 0.999813217669, 6.74428212096, -0.000801681546, -0.001647222449, 8.779803646564, -0.039137857614, 0.995562068578, 6.732050926176, -0.01303287633, -0.039137857614), ('failed', 5, 0.006963788301, 7.165911938936, (5, 2, 42.0, 0.006632975363), 0.03458935694, 0.007398261487, 8.861924686192, 0.042983182014, 1.004873961574, 6.74428212096, -0.000801681546, 0.042983182014, 8.823281907433, 0.004340403255, 1.000492168278, 6.732050926176, -0.01303287633, 0.004340403255), ('found', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('g', 6, 0.008356545961, 6.902877533102, (5, 5, 32.416666666667, 0.005119498842), 0.039983649859, 0.008552038056, 8.829846582985, 0.010905078806, 1.001236551892, 6.744687273059, -0.000396529447, 0.010905078806, 8.869382022472, 0.050440518294, 1.005719566035, 6.731647477201, -0.013436325305, 0.050440518294), ('get', 4, 0.005571030641, 7.487840033823, (4, 2, 41.0, 0.006475047378), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.809523809524, -0.009417694654, 0.998932106007, 6.732862933377, -0.012220869129, -0.009417694654), ('group', 13, 0.018105849582, 5.787400315682, (12, 5, 117.6, 0.018572331017), 0.072631981547, 0.015535136798, 8.817294281729, -0.001647222449, 0.999813217669, 6.746341431773, 0.001257629266, -0.001647222449, 8.839716312057, 0.020774807878, 1.002355703104, 6.736382627783, -0.008701174723, 0.020774807878), ('help', 5, 0.006963788301, 7.165911938936, (2, 4, 12.461538461538, 0.001968025657), 0.03458935694, 0.007398261487, 8.831241283124, 0.012299778946, 1.001394700139, 6.74428212096, -0.000801681546, 0.012299778946, 8.844319775596, 0.025378271418, 1.002877700391, 6.732050926176, -0.01303287633, 0.025378271418), ('hint', 5, 0.006963788301, 7.165911938936, (5, 1, 50.5, 0.007975363234), 0.03458935694, 0.007398261487, 8.818688981869, -0.000252522309, 0.999971365916, 6.74428212096, -0.000801681546, -0.000252522309, 8.788218793829, -0.030722710349, 0.996516281423, 6.732050926176, -0.01303287633, -0.030722710349), ('is_file', 10, 0.013927576602, 6.165911938936, (10, 6, 85.933333333333, 0.013571278164), 0.059524853427, 0.012731674411, 8.838214783821, 0.019273279643, 1.002185441375, 6.745788837085, 0.000705034578, 0.019273279643, 8.824858757062, 0.005917252884, 1.000670970873, 6.733029712319, -0.012054090187, 0.005917252884), ('join', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('len', 4, 0.005571030641, 7.487840033823, (4, 2, 32.5, 0.005132659507), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.823529411765, 0.004587907586, 1.000520233362, 6.732862933377, -0.012220869129, 0.004587907586), ('line', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.811188811189, -0.007752692989, 0.999120904364, 6.734185324556, -0.01089847795, -0.007752692989), ('lines', 6, 0.008356545961, 6.902877533102, (6, 1, 60.5, 0.009554643083), 0.039983649859, 0.008552038056, 8.818688981869, -0.000252522309, 0.999971365916, 6.744687273059, -0.000396529447, -0.000252522309, 8.773876404494, -0.045065099684, 0.994889965007, 6.731647477201, -0.013436325305, -0.045065099684), ('link', 7, 0.009749303621, 6.680485111765, (7, 3, 68.333333333333, 0.010791745631), 0.045144729721, 0.009655933062, 8.818688981869, -0.000252522309, 0.999971365916, 6.745024197634, -5.9604872e-05, -0.000252522309, 8.819971870605, 0.001030366427, 1.000116835612, 6.731585511038, -0.013498291468, 0.001030366427), ('list', 12, 0.016713091922, 5.902877533102, (12, 8, 91.933333333333, 0.014518846073), 0.068382667174, 0.014626257835, 8.817294281729, -0.001647222449, 0.999813217669, 6.746173559913, 0.001089757407, -0.001647222449, 8.890934844193, 0.071993340014, 1.008163489913, 6.735083262681, -0.010000539825, 0.071993340014), ('m', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('matched', 6, 0.008356545961, 6.902877533102, (6, 2, 52.5, 0.008291219204), 0.039983649859, 0.008552038056, 8.817294281729, -0.001647222449, 0.999813217669, 6.744687273059, -0.000396529447, -0.001647222449, 8.821629213483, 0.002687709305, 1.000304765521, 6.731647477201, -0.013436325305, 0.002687709305), ('minimum', 3, 0.004178272981, 7.902877533102, (3, 1, 30.5, 0.004816803538), 0.022887983066, 0.004895473597, 8.803347280335, -0.015594223844, 0.998231735199, 6.74308999687, -0.001993805636, -0.015594223844, 8.812587412587, -0.006354091591, 0.999279494984, 6.734185324556, -0.01089847795, -0.006354091591), ('missing', 4, 0.005571030641, 7.487840033823, (4, 0, 40, 0.006317119394), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.812324929972, -0.006616574206, 0.999249731478, 6.732862933377, -0.012220869129, -0.006616574206), ('model', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.801398601399, -0.01754290278, 0.998010770026, 6.734185324556, -0.01089847795, -0.01754290278), ('name', 12, 0.016713091922, 5.902877533102, (12, 4, 105.833333333333, 0.016714045062), 0.068382667174, 0.014626257835, 8.817294281729, -0.001647222449, 0.999813217669, 6.746173559913, 0.001089757407, -0.001647222449, 8.800283286119, -0.018658218059, 0.997884301869, 6.735083262681, -0.010000539825, -0.018658218059), ('ok', 5, 0.006963788301, 7.165911938936, (5, 0, 50, 0.007896399242), 0.03458935694, 0.007398261487, 8.817294281729, -0.001647222449, 0.999813217669, 6.74428212096, -0.000801681546, -0.001647222449, 8.810659186536, -0.008282317643, 0.99906084901, 6.732050926176, -0.01303287633, -0.008282317643), ('os', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('p', 4, 0.005571030641, 7.487840033823, (4, 1, 32.5, 0.005132659507), 0.028914625114, 0.006184502296, 8.838214783821, 0.019273279643, 1.002185441375, 6.74377371374, -0.001310088766, 0.019273279643, 8.833333333333, 0.014391829155, 1.00163192251, 6.732862933377, -0.012220869129, 0.014391829155), ('parser', 7, 0.009749303621, 6.680485111765, (5, 4, 42.346153846154, 0.006687642743), 0.045144729721, 0.009655933062, 8.817294281729, -0.001647222449, 0.999813217669, 6.745024197634, -5.9604872e-05, -0.001647222449, 8.870604781997, 0.051663277819, 1.005858217542, 6.731585511038, -0.013498291468, 0.051663277819), ('path', 10, 0.013927576602, 6.165911938936, (9, 5, 79.8, 0.01260265319), 0.059524853427, 0.012731674411, 8.829846582985, 0.010905078806, 1.001236551892, 6.745788837085, 0.000705034578, 0.010905078806, 8.809322033898, -0.00961947028, 0.998909226206, 6.733029712319, -0.012054090187, -0.00961947028), ('plugin', 4, 0.005571030641, 7.487840033823, (4, 1, 33.833333333333, 0.005343230154), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.803921568627, -0.015019935551, 0.998296855065, 6.732862933377, -0.012220869129, -0.015019935551), ('print', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('proc', 8, 0.011142061281, 6.487840033823, (8, 4, 70.833333333333, 0.011186565593), 0.050106161865, 0.01071712574, 8.829846582985, 0.010905078806, 1.001236551892, 6.745312630125, 0.000228827618, 0.010905078806, 8.83661971831, 0.017678214132, 1.002004573239, 6.731817504412, -0.013266298094, 0.017678214132), ('r', 7, 0.009749303621, 6.680485111765, (6, 5, 42.416666666667, 0.00669877869), 0.045144729721, 0.009655933062, 8.829846582985, 0.010905078806, 1.001236551892, 6.745024197634, -5.9604872e-05, 0.010905078806, 8.895921237693, 0.076979733515, 1.008728908507, 6.731585511038, -0.013498291468, 0.076979733515), ('readme', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('rel', 9, 0.012534818942, 6.317915032381, (9, 4, 70.2, 0.011086544536), 0.054893043072, 0.011740984002, 8.817294281729, -0.001647222449, 0.999813217669, 6.745564805114, 0.000481002608, -0.001647222449, 8.743300423131, -0.075641081047, 0.991422884366, 6.732308038576, -0.01277576393, -0.075641081047), ('returncode', 4, 0.005571030641, 7.487840033823, (4, 3, 33.5, 0.005290587492), 0.028914625114, 0.006184502296, 8.81589958159, -0.003041922588, 0.999655069422, 6.74377371374, -0.001310088766, -0.003041922588, 8.830532212885, 0.011590708707, 1.001314297039, 6.732862933377, -0.012220869129, 0.011590708707), ('rgb', 8, 0.011142061281, 6.487840033823, (7, 3, 81.5, 0.012871130764), 0.050106161865, 0.01071712574, 8.81589958159, -0.003041922588, 0.999655069422, 6.745312630125, 0.000228827618, -0.003041922588, 8.811267605634, -0.007673898544, 0.999129839047, 6.731817504412, -0.013266298094, -0.007673898544), ('root', 23, 0.032033426184, 4.964278077766, (23, 13, 216.1, 0.034128237524), 0.110226229975, 0.023576109655, 8.81450488145, -0.004436622728, 0.999496921175, 6.74752450437, 0.002440701863, -0.004436622728, 8.837410071942, 0.018468567764, 1.002094193249, 6.757046075386, 0.01196227288, 0.018468567764), ('run', 4, 0.005571030641, 7.487840033823, (4, 2, 34.666666666667, 0.005474836808), 0.028914625114, 0.006184502296, 8.828451882845, 0.009510378667, 1.001078403645, 6.74377371374, -0.001310088766, 0.009510378667, 8.837535014006, 0.018593509827, 1.002108360716, 6.732862933377, -0.012220869129, 0.018593509827), ('s', 6, 0.008356545961, 6.902877533102, (4, 3, 34.5, 0.005448515477), 0.039983649859, 0.008552038056, 8.845188284519, 0.026246780341, 1.00297618261, 6.744687273059, -0.000396529447, 0.026246780341, 8.828651685393, 0.009710181215, 1.001101059715, 6.731647477201, -0.013436325305, 0.009710181215), ('shutil', 3, 0.004178272981, 7.902877533102, (3, 2, 31.0, 0.00489576753), 0.022887983066, 0.004895473597, 8.81589958159, -0.003041922588, 0.999655069422, 6.74308999687, -0.001993805636, -0.003041922588, 8.811188811189, -0.007752692989, 0.999120904364, 6.734185324556, -0.01089847795, -0.007752692989), ('spec', 4, 0.005571030641, 7.487840033823, (4, 0, 40, 0.006317119394), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.812324929972, -0.006616574206, 0.999249731478, 6.732862933377, -0.012220869129, -0.006616574206), ('st_size', 3, 0.004178272981, 7.902877533102, (3, 2, 24.333333333333, 0.003842914298), 0.022887983066, 0.004895473597, 8.81589958159, -0.003041922588, 0.999655069422, 6.74308999687, -0.001993805636, -0.003041922588, 8.826573426573, 0.007631922395, 1.000865401181, 6.734185324556, -0.01089847795, 0.007631922395), ('stat', 3, 0.004178272981, 7.902877533102, (3, 2, 24.333333333333, 0.003842914298), 0.022887983066, 0.004895473597, 8.81589958159, -0.003041922588, 0.999655069422, 6.74308999687, -0.001993805636, -0.003041922588, 8.826573426573, 0.007631922395, 1.000865401181, 6.734185324556, -0.01089847795, 0.007631922395), ('status', 5, 0.006963788301, 7.165911938936, (5, 2, 42.0, 0.006632975363), 0.03458935694, 0.007398261487, 8.818688981869, -0.000252522309, 0.999971365916, 6.74428212096, -0.000801681546, -0.000252522309, 8.824684431978, 0.005742927799, 1.000651203752, 6.732050926176, -0.01303287633, 0.005742927799), ('str', 21, 0.029247910864, 5.095522611044, (18, 6, 183.0, 0.028900821226), 0.103302074872, 0.022095113344, 8.81589958159, -0.003041922588, 0.999655069422, 6.747337160717, 0.002253358211, -0.003041922588, 8.827833572453, 0.008892068275, 1.001008292012, 6.751958449588, 0.006874647082, 0.008892068275), ('strict', 4, 0.005571030641, 7.487840033823, (4, 2, 32.0, 0.005053695515), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.824929971989, 0.005988467811, 1.000679046097, 6.732862933377, -0.012220869129, 0.005988467811), ('subprocess', 4, 0.005571030641, 7.487840033823, (4, 2, 34.666666666667, 0.005474836808), 0.028914625114, 0.006184502296, 8.829846582985, 0.010905078806, 1.001236551892, 6.74377371374, -0.001310088766, 0.010905078806, 8.837535014006, 0.018593509827, 1.002108360716, 6.732862933377, -0.012220869129, 0.018593509827), ('tail', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('text', 5, 0.006963788301, 7.165911938936, (5, 1, 50.5, 0.007975363234), 0.03458935694, 0.007398261487, 8.818688981869, -0.000252522309, 0.999971365916, 6.74428212096, -0.000801681546, -0.000252522309, 8.810659186536, -0.008282317643, 0.99906084901, 6.732050926176, -0.01303287633, -0.008282317643), ('tool', 4, 0.005571030641, 7.487840033823, (4, 1, 34.6, 0.005464308275), 0.028914625114, 0.006184502296, 8.817294281729, -0.001647222449, 0.999813217669, 6.74377371374, -0.001310088766, -0.001647222449, 8.791316526611, -0.027624977568, 0.996867540446, 6.732862933377, -0.012220869129, -0.027624977568), ('tuple', 3, 0.004178272981, 7.902877533102, (3, 2, 19.333333333333, 0.003053274374), 0.022887983066, 0.004895473597, 8.859135285914, 0.040193781735, 1.00455766508, 6.74308999687, -0.001993805636, 0.040193781735, 8.841958041958, 0.02301653778, 1.002609897998, 6.734185324556, -0.01089847795, 0.02301653778), ('validator', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.794979079498, -0.02396242468, 0.997282845717, 6.74308999687, -0.001993805636, -0.02396242468, 8.793006993007, -0.025934511171, 0.997059226307, 6.734185324556, -0.01089847795, -0.025934511171), ('visual', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192), ('visuals', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.836363636364, 0.017422132185, 1.001975535519, 6.734185324556, -0.01089847795, 0.017422132185), ('w', 3, 0.004178272981, 7.902877533102, (2, 2, 31.0, 0.00489576753), 0.022887983066, 0.004895473597, 8.81589958159, -0.003041922588, 0.999655069422, 6.74308999687, -0.001993805636, -0.003041922588, 8.812587412587, -0.006354091591, 0.999279494984, 6.734185324556, -0.01089847795, -0.006354091591), ('which', 3, 0.004178272981, 7.902877533102, (3, 2, 31.0, 0.00489576753), 0.022887983066, 0.004895473597, 8.81589958159, -0.003041922588, 0.999655069422, 6.74308999687, -0.001993805636, -0.003041922588, 8.811188811189, -0.007752692989, 0.999120904364, 6.734185324556, -0.01089847795, -0.007752692989), ('world', 8, 0.011142061281, 6.487840033823, (8, 2, 77.833333333333, 0.012292061487), 0.050106161865, 0.01071712574, 8.807531380753, -0.011410123425, 0.99870617994, 6.745312630125, 0.000228827618, -0.011410123425, 8.794366197183, -0.024575306995, 0.997213349586, 6.731817504412, -0.013266298094, -0.024575306995), ('wrong', 3, 0.004178272981, 7.902877533102, (3, 0, 30, 0.004737839545), 0.022887983066, 0.004895473597, 8.817294281729, -0.001647222449, 0.999813217669, 6.74308999687, -0.001993805636, -0.001647222449, 8.813986013986, -0.004955490192, 0.999438085604, 6.734185324556, -0.01089847795, -0.004955490192)], (83, (0.012917702992, -0.001782573095, -0.075641081047, 0.338722729398), (0.004217239583, -0.001647222449, -0.02396242468, 0.042983182014)), ((0, 15, 27, 16, 21, 4), ([], ['Path', 'args', 'candidates', 'check', 'counts', 'expected', 'hint', 'lines', 'model', 'name', 'plugin', 'rel', 'tool', 'validator', 'world'], ['Optional', 'arg', 'argv', 'attrib', 'colour', 'diffuse', 'found', 'get', 'join', 'line', 'm', 'minimum', 'missing', 'ok', 'os', 'path', 'print', 'readme', 'rgb', 'shutil', 'spec', 'tail', 'text', 'visual', 'w', 'which', 'wrong'], ['PASS', 'allow_unbuilt', 'bool', 'detail', 'exc', 'failed', 'is_file', 'len', 'link', 'matched', 's', 'st_size', 'stat', 'status', 'str', 'strict'], ['WARN', 'action', 'add_argument', 'b', 'base', 'c', 'cand', 'g', 'group', 'help', 'list', 'p', 'parser', 'proc', 'r', 'returncode', 'root', 'run', 'subprocess', 'tuple', 'visuals'], ['Check', 'FAIL', 'append', 'checks']), [('checks', 43, 4.061575279121, 307.466666666667, 0.320317755081, 0.024852080201), ('Check', 33, 4.443445914465, 227.6, 0.338722729398, -0.001647222449), ('root', 23, 4.964278077766, 216.1, 0.018468567764, -0.004436622728), ('append', 22, 5.028408415186, 139.833333333333, 0.169564242948, 0.012299778946), ('str', 21, 5.095522611044, 183.0, 0.008892068275, -0.003041922588), ('FAIL', 19, 5.239912520379, 156.2, 0.100944046609, 0.010905078806), ('WARN', 14, 5.680485111765, 114.033333333333, 0.044694859458, 0.009510378667), ('PASS', 13, 5.787400315682, 110.833333333333, 0.005171970999, 0.010905078806), ('group', 13, 5.787400315682, 117.6, 0.020774807878, -0.001647222449), ('Path', 12, 5.902877533102, 110.0, -0.014408926275, -0.001647222449)], [('Optional', 3, 7.902877533102, 30, -0.004955490192, -0.001647222449), ('arg', 3, 7.902877533102, 22.5, -0.004955490192, -0.001647222449), ('argv', 3, 7.902877533102, 30, -0.004955490192, -0.001647222449), ('attrib', 3, 7.902877533102, 31.0, -0.007752692989, -0.003041922588), ('base', 3, 7.902877533102, 30, 0.017422132185, 0.020667979783), ('found', 3, 7.902877533102, 30, -0.004955490192, -0.001647222449), ('join', 3, 7.902877533102, 30, -0.004955490192, -0.001647222449), ('line', 3, 7.902877533102, 30, -0.007752692989, -0.001647222449), ('m', 3, 7.902877533102, 30, -0.004955490192, -0.001647222449), ('minimum', 3, 7.902877533102, 30.5, -0.006354091591, -0.015594223844)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-lzma inventory")
 if any("identifier-lzma" in t for t in md_texts): p.append("md identifier-lzma anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lzma"]))
if __name__=="__main__": unittest.main()
