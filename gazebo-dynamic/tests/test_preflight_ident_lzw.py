import ast,collections,math,os,unittest
# Distinct case-sensitively; LZW dictionary-coding parse profile.
# Prefix rule: emission crossing k counted in first prefix >= its end position.
# Reset variant: continue current w only if one-symbol phrase, else reset w to its last symbol.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 5206, 7.25069637883, 0.505612576324, 1.074960162265, 0.930267032309, 363.029829800603, 563, 562, 735, 447, 0.793960923623, 116, 0.206039076377, 5, 263, 311, 3, 735, 5744, 538, 6462, 1256, 5744, 538, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953, 7.871866295265, 0.874651810585, 9.194174434679, 31, 6.785515320334, 605, 6.770194986072, 4849, 6.898328690808, 28, 6.782729805014, 8.532033426184, 8.994428969359, 9.545961002786, 8.392757660167, 7.505571030641), [(-183, 0.96604193728, 183), (-820, 0.863923000332, 820), (-920, 0.84982043748, 920), (-1252, 0.80613192939, 1252), (-1648, 0.759556463379, 1648), (336, 1.068993839836, -336), (253, 1.051080153442, -253), (336.0, 1.068993839836, -336.0), (10, 1.001924557352, -10), (-538, 0.906337047354, 538), (-538, 0.906337047354, 538), (363.029829800603, 1.074960162265, -363.029829800603), (361.029829800603, 1.074516419527, -361.029829800603), (345, 1.070973050813, -345), (334, 1.06855500821, -334), (-1395.417244099215, 0.788618535611, 1395.417244099215), (-446, 0.921089879689, 446), (287.755493535626, 1.058507764947, -287.755493535626), (349.230876850457, 1.07190600747, -349.230876850457), (729.442640524726, 1.162947234214, -729.442640524726), (-1058, 0.831098339719, 1058)], ([(1, 447, 0.793960923623), (2, 88, 0.156305506217), (3, 19, 0.033747779751), (4, 7, 0.01243339254), (5, 2, 0.003552397869)], [(1, 447), (2, 176), (3, 57), (4, 28), (5, 10)], (1.275310834813, 1.0, 0.619870525362, 1, 5), (9.246891651865, 9.0, 0.695943665151, 8, 10), (153.520426287744, 112.0, 155.162119509069, 0, 704), [(2, 446, 0.79359430605), (3, 88, 0.156583629893), (4, 19, 0.033807829181), (5, 7, 0.012455516014), (6, 2, 0.003558718861)], [(8, 84, 0.14920071048), (9, 256, 0.454706927176), (10, 223, 0.396092362345)], ('append', 'checks', 'Check', 'WARN', 'checks'), True), [(1, 1, 12, ('PASS',), 1, 8, 8, 173), (2, 2, 22, ('WARN',), 1, 8, 16, 174), (3, 3, 6, ('FAIL',), 1, 8, 24, 175), (4, 4, 15, ('REQUIRED_FILES',), 1, 8, 32, 176), (5, 5, 16, ('REQUIRED_MODULES',), 1, 8, 40, 177), (6, 6, 19, ('TOOLS',), 1, 8, 48, 178), (7, 7, 1, ('COLOUR_GROUPS',), 1, 8, 56, 179), (8, 8, 2, ('COLOUR_MIN_COUNT',), 1, 8, 64, 180), (9, 9, 59, ('dataclass',), 1, 8, 72, 181), (10, 10, 3, ('Check',), 1, 8, 80, 182)], [(554, 708, 89, ('indent',), 1, 10, 5116, 726), (555, 709, 124, ('print',), 1, 10, 5126, 727), (556, 710, 597, ('render_text', 'root'), 2, 10, 5136, 728), (557, 712, 54, ('checks',), 1, 10, 5146, 729), (558, 713, 152, ('strict',), 1, 10, 5156, 730), (559, 714, 36, ('args',), 1, 10, 5166, 731), (560, 715, 73, ('failed',), 1, 10, 5176, 732), (561, 716, 26, ('__name__',), 1, 10, 5186, 733), (562, 717, 18, ('SystemExit',), 1, 10, 5196, 734), (563, 718, 104, ('main',), 1, 10, 5206, 735)], ((173, ('PASS', 'WARN'), 2, 1), (174, ('WARN', 'FAIL'), 2, 2), (175, ('FAIL', 'REQUIRED_FILES'), 2, 3), (176, ('REQUIRED_FILES', 'REQUIRED_MODULES'), 2, 4), (177, ('REQUIRED_MODULES', 'TOOLS'), 2, 5), (178, ('TOOLS', 'COLOUR_GROUPS'), 2, 6), (179, ('COLOUR_GROUPS', 'COLOUR_MIN_COUNT'), 2, 7), (180, ('COLOUR_MIN_COUNT', 'dataclass'), 2, 8), (181, ('dataclass', 'Check'), 2, 9), (182, ('Check', 'group'), 2, 10)), ((725, ('c', 'checks', 'indent'), 3, 553), (726, ('indent', 'print'), 2, 554), (727, ('print', 'render_text'), 2, 555), (728, ('render_text', 'root', 'checks'), 3, 556), (729, ('checks', 'strict'), 2, 557), (730, ('strict', 'args'), 2, 558), (731, ('args', 'failed'), 2, 559), (732, ('failed', '__name__'), 2, 560), (733, ('__name__', 'SystemExit'), 2, 561), (734, ('SystemExit', 'main'), 2, 562)), [(1, 1, 8, 8.0, 0.0, 0.0), (2, 2, 16, 8.0, 0.0, 1.0), (4, 4, 32, 8.0, 0.0, 1.0), (8, 8, 64, 8.0, 0.0, 1.0), (16, 16, 128, 8.0, 0.0, 1.0), (32, 31, 248, 7.75, -0.25, 0.96875), (64, 54, 432, 6.75, -1.0, 0.870967741935), (128, 110, 906, 7.078125, 0.328125, 1.048611111111), (256, 207, 1779, 6.94921875, -0.12890625, 0.98178807947), (718, 563, 5206, 7.25069637883, 0.30147762883, 1.043382952772)], [(7.841225626741, 563, 735, 0.590529247911, 1.08144448713, 1), (6.272980501393, 563, 735, -0.977715877437, 0.865155589704, 1), (5.525069637883, 563, 735, -1.725626740947, 0.76200537841, 1), (7.710306406685, 692, 256, 0.459610027855, 1.063388398002, 1), (7.391364902507, 599, 512, 0.140668523677, 1.01940069151, 1), (7.25069637883, 563, 735, 0.0, 1.0, 1), (7.25069637883, 563, 735, 0.0, 1.0, 1), (6.863509749304, 616, 200, -0.387186629526, 0.946600076834, 1), (7.111420612813, 586, 418, -0.139275766017, 0.980791394545, 1), (7.25069637883, 563, 735, 0.0, 1.0, 1), (7.25069637883, 563, 735, 0.0, 1.0, 1), (7.25069637883, 563, 735, 0.0, 1.0, 1), (7.25069637883, 563, 735, 0.0, 1.0, 1), (7.25348189415, 563, 735, 0.00278551532, 1.000384172109, 1), (7.58495821727, 587, 759, 0.33426183844, 1.046100653093, 1), (7.278551532033, 565, 737, 0.027855153203, 1.003841721091, 1), (7.25069637883, 563, 735, 0.0, 1.0, 1), (7.25069637883, 563, 735, 0.0, 1.0, 1), (7.292479108635, 566, 738, 0.041782729805, 1.005762581637, 1), (6.986072423398, 552, 684, -0.264623955432, 0.963503649635, 1), (6.903988183161, 518, 649, -0.346708195669, 0.95218277286, 1), (6.986072423398, 552, 684, -0.264623955432, 0.963503649635, 1), (5.387186629526, 429, 602, -1.863509749304, 0.742988859009, 1), (6.821727019499, 532, 705, -0.428969359331, 0.940837495198, 1), (7.239554317549, 562, 735, -0.011142061281, 0.998463311564, 1)], 0.6107434329284556, [], [(7.257301808067, 0.006605429237, 1.000911006184), (7.244072524407, -0.006623854423, 0.999086452655)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (5.202465398381, 5.817416309268, 5.913954913803, 6.234463080858, 6.616755954816, 4.701430040845, 4.781557082609, 19.408121055678, 4.692741566437, 3361.070678535174, 4.703360812936, 419.354044238767, 6.372916086974, 21.487562597358, 5.456361928308, 0.606262436479, 4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.760487228135, 1.11274689098, 0.254874651811, 1.035151747983, 13.086226396776), (1.647673857661, 1.244277744488, 1.142061281337, 1.157510564733, 28.352656470368), (1.786949623678, 1.264926230125, 1.281337047354, 1.176719170188, 30.749270296677), (2.249345166853, 1.33347920244, 1.743732590529, 1.2404917403, 38.706028200025), (2.800877200279, 1.415247205563, 2.295264623955, 1.316557817902, 48.196618952211), (0.037646002508, 1.005581250524, -0.467966573816, 0.93545908567, 0.647800638229), (0.153244888302, 1.022719493603, -0.352367688022, 0.951402228198, 2.636990114066), (21.254916197494, 4.151171552472, 20.74930362117, 3.861698040722, 365.74795093823), (0.025111183566, 1.003722886817, -0.480501392758, 0.933730311179, 0.432105393861), (4842.254916197494, 718.893959211947, 4841.74930362117, 668.763349980791, 83324.00829360238), (0.040431517828, 1.005994220237, -0.465181058496, 0.935843257779, 0.695732914755), (598.254916197494, 89.69495675876, 597.74930362117, 83.440261237034, 10294.583507403117), (2.449090632172, 1.363092691489, 1.943478055848, 1.268040192873, 42.143185701419), (24.254916197494, 4.595939933093, 23.74930362117, 4.275451402228, 417.371012756938), (1.126782492759, 1.167052408206, 0.621169916435, 1.08567038033, 19.38932075997), (-5.870431991921, 0.129672489801, -6.376044568245, 0.120630042259, -101.016557873823), (0.104838908447, 1.015543010512, -0.400773667877, 0.944726182571, 1.804035150589), (0.019218597424, 1.002849274818, -0.4863939789, 0.932917618738, 0.330707614289), (-4.94424814791, 0.266984919287, -5.449860724234, 0.248367268536, -85.079075928864), (-0.510324248919, 0.924341303405, -1.015936825243, 0.859884241159, -8.781500083184), (-5.945361966623, 0.118563661965, -6.450974542947, 0.110295865955, -102.305929445858), (1.979150180781, 1.293421140305, 1.473537604457, 1.203227045716, 34.056597376985), (-1.472593310173, 0.781679019373, -1.978205886497, 0.72717022157, -25.339925161621), (0.037646002508, 1.005581250524, -0.467966573816, 0.93545908567, 0.647800638229), (-6.707437799998, 0.005581250524, -7.213050376322, 0.005192053362, -115.419492064818), (0.491684999722, 1.072895313701, -0.013927576602, 0.998079139454, 8.460761711998), (1.254916197494, 1.186049014992, 0.74930362117, 1.103342297349, 21.594205480175), (0.0, 1.0, -0.505612576324, 0.930267032309, 0.0), (0.00278551532, 1.000412969713, -0.502827061004, 0.930651204418, 0.047932276526), (0.435776669888, 1.06460656126, -0.069835906436, 0.990368386319, 7.498708656262), (-0.424755749412, 0.937027357725, -0.930368325736, 0.871685659263, -7.30906410325), (0.117028987895, 1.017350264477, -0.388583588429, 0.946407411354, 2.013798225568), (-0.149010983907, 0.977908208664, -0.654623560231, 0.909715767144, -2.564134411302), (0.152263316386, 1.022573969552, -0.353349259938, 0.951266851972, 2.620099531505), (0.121880812774, 1.018069577242, -0.38373176355, 0.947076564305, 2.097286910775), (0.0, 1.0, -0.505612576324, 0.930267032309, 0.0), (0.118854667432, 1.017620932654, -0.386757908892, 0.946659205036, 2.045213948088), (-0.288570643003, 0.957217634139, -0.794183219327, 0.890468007784, -4.965633380939), (0.228275469108, 1.03384323691, -0.277337107216, 0.961750279873, 3.928092884478), (-0.15750412887, 0.976649047887, -0.663116705194, 0.908544411385, -2.71028179379), (0.092653593457, 1.013736462907, -0.412958982867, 0.943045610892, 1.594354060915), (-0.014538473218, 0.99784458227, -0.520151049542, 0.928261918254, -0.250173500568), (-0.146929002471, 0.978216875168, -0.652541578795, 0.910002909417, -2.528308325846), (0.212411400053, 1.031491291476, -0.293201176271, 0.959562342573, 3.655108945308), (0.172801912976, 1.025618942334, -0.332810663348, 0.954099489765, 2.973521278643), (0.158849406816, 1.023550397811, -0.346763169508, 0.95217519099, 2.733430915973), (0.19707867481, 1.029218121017, -0.308533901514, 0.957447687037, 3.391268204292), (0.170808028319, 1.025323336718, -0.334804548005, 0.953824497605, 2.939211135014), (0.290845648221, 1.043119649323, -0.214766928103, 0.970379820519, 5.004780959279), (-6.686970240576, 0.008615691611, -7.1925828169, 0.008014893866, -115.067292703047), (0.232103237456, 1.03441072702, -0.273509338867, 0.962278197213, 3.99395992518), (-6.722930859202, 0.003284309573, -7.228543435526, 0.00305528492, -115.686091782503), (-5.324541704921, 0.210604069449, -5.830154281245, 0.195918022679, -91.623048529806), (-0.719959631908, 0.893261573468, -1.225572208231, 0.830971793025, -12.388840194979), (-6.658682846018, 0.012809471167, -7.164295422342, 0.011916228728, -114.580532063726)], [(82.884477207213, 1.772681749895, 37.861057955352, 1.248608312601), (82.131415982723, 1.765661416482, 37.107996730862, 1.243663461865), (83.17769237595, 1.775415217214, 38.154273124089, 1.250533661027), (200.55717355848, 2.869672983902, 155.533754306619, 2.021286416673), (144.275553475717, 2.344993548647, 99.252134223856, 1.651722559907), (66.731415982723, 1.622096549461, 21.707996730862, 1.142541934342), (66.731415982723, 1.622096549461, 21.707996730862, 1.142541934342), (106.674312918656, 1.994459970698, 61.650893666795, 1.404820294851), (98.764746985081, 1.920723880994, 53.74132773322, 1.352883451393), (89.051457875514, 1.830172773243, 44.028038623653, 1.289102761002), (76.208520857169, 1.710445854724, 31.185101605308, 1.204771760407), (-81.114733810244, 0.243816495264, -126.138153062105, 0.17173488854), (-100.81228135932, 0.060188196918, -145.835700611181, 0.042394232917), (-107.027636942068, 0.002246203559, -152.051056193929, 0.001582138721)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.073376872839, 0.073376872839, 9.317073170732, 390.268292682927, 9.317073170732), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.156646177488, 0.230023050327, 8.321428571429, 256.142857142857, 8.321428571429), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.117908823153, 0.347931873479, 8.184444444444, 326.52, 8.184444444444), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.108560635165, 0.456492508644, 7.849537037037, 248.333333333333, 7.849537037037), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.057209629914, 0.513702138558, 7.445833333333, 358.625, 7.445833333333), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.042002817262, 0.55570495582, 7.288888888889, 442.8, 7.288888888889), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.056921500832, 0.612626456653, 7.055555555556, 340.666666666667, 7.055555555556), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.03207837111, 0.644704827763, 6.958333333333, 178.333333333333, 6.958333333333), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.01253361506, 0.657238442822, 7.25, 101.0, 7.25), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.069247022666, 0.726485465489, 7.21, 271.6, 7.21), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.273514534511, 1.0, 6.008087201125, 40.083333333333, 6.008087201125)], [('Check', 33, 0.045961002786, 4.443445914465, (33, 26, 146.216666666667, 0.02808618261), 0.14155814241, 0.030277641617, 7.246861924686, -0.003834454144, 0.999471160569, 6.748264499571, 0.003180697065, -0.003834454144, 7.451094890511, 0.200398511681, 1.027638519283, 6.788085771794, 0.043001969288, 0.200398511681), ('FAIL', 19, 0.026462395543, 5.239912520379, (19, 8, 136.666666666667, 0.026251760789), 0.096112230094, 0.020557289099, 7.246861924686, -0.003834454144, 0.999471160569, 6.747130562041, 0.002046759535, -0.003834454144, 7.258941344778, 0.008244965948, 1.001137127459, 6.747305510425, 0.002221707919, 0.008244965948), ('Optional', 3, 0.004178272981, 7.902877533102, (3, 0, 26.0, 0.004994237418), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('PASS', 13, 0.018105849582, 5.787400315682, (13, 5, 92.5, 0.017767960046), 0.072631981547, 0.015535136798, 7.232914923291, -0.017781455539, 0.997547620999, 6.746341431773, 0.001257629266, -0.017781455539, 7.225531914894, -0.025164463936, 0.996529372819, 6.736382627783, -0.008701174723, -0.025164463936), ('Path', 12, 0.016713091922, 5.902877533102, (12, 6, 74.5, 0.014310411064), 0.068382667174, 0.014626257835, 7.246861924686, -0.003834454144, 0.999471160569, 6.746173559913, 0.001089757407, -0.003834454144, 7.28611898017, 0.03542260134, 1.004885406793, 6.735083262681, -0.010000539825, 0.03542260134), ('WARN', 14, 0.019498607242, 5.680485111765, (14, 6, 94.05, 0.018065693431), 0.076774054808, 0.016421078134, 7.260808926081, 0.010112547251, 1.001394700139, 6.746496363775, 0.001412561269, 0.010112547251, 7.235795454545, -0.014900924285, 0.997944897496, 6.737846384011, -0.007237418495, -0.014900924285), ('action', 4, 0.005571030641, 7.487840033823, (4, 3, 23.333333333333, 0.00448200794), 0.028914625114, 0.006184502296, 7.260808926081, 0.010112547251, 1.001394700139, 6.74377371374, -0.001310088766, 0.010112547251, 7.24649859944, -0.00419777939, 0.999421051555, 6.732862933377, -0.012220869129, -0.00419777939), ('add_argument', 5, 0.006963788301, 7.165911938936, (5, 4, 26.666666666667, 0.005122294788), 0.03458935694, 0.007398261487, 7.260808926081, 0.010112547251, 1.001394700139, 6.74428212096, -0.000801681546, 0.010112547251, 7.256661991585, 0.005965612755, 1.00082276411, 6.732050926176, -0.01303287633, 0.005965612755), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (4, 1, 32.0, 0.006146753746), 0.028914625114, 0.006184502296, 7.260808926081, 0.010112547251, 1.001394700139, 6.74377371374, -0.001310088766, 0.010112547251, 7.232492997199, -0.018203381631, 0.997489429886, 6.732862933377, -0.012220869129, -0.018203381631), ('append', 22, 0.030640668524, 5.028408415186, (22, 19, 85.383333333333, 0.016400947625), 0.106795816915, 0.022842384166, 7.274755927476, 0.024059548646, 1.003318239709, 6.747433012532, 0.002349210026, 0.024059548646, 7.405172413793, 0.154476034963, 1.021304992913, 6.754449992292, 0.009366189786, 0.154476034963), ('arg', 3, 0.004178272981, 7.902877533102, (3, 1, 20.0, 0.003841721091), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('args', 7, 0.009749303621, 6.680485111765, (7, 1, 65.0, 0.012485593546), 0.045144729721, 0.009655933062, 7.246861924686, -0.003834454144, 0.999471160569, 6.745024197634, -5.9604872e-05, -0.003834454144, 7.220815752461, -0.029880626369, 0.995878930132, 6.731585511038, -0.013498291468, -0.029880626369), ('argv', 3, 0.004178272981, 7.902877533102, (3, 0, 30.0, 0.005762581637), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('attrib', 3, 0.004178272981, 7.902877533102, (3, 2, 18.0, 0.003457548982), 0.022887983066, 0.004895473597, 7.260808926081, 0.010112547251, 1.001394700139, 6.74308999687, -0.001993805636, 0.010112547251, 7.264335664336, 0.013639285506, 1.001881100075, 6.734185324556, -0.01089847795, 0.013639285506), ('b', 7, 0.009749303621, 6.680485111765, (7, 4, 37.333333333333, 0.007171212703), 0.045144729721, 0.009655933062, 7.260808926081, 0.010112547251, 1.001394700139, 6.745024197634, -5.9604872e-05, 0.010112547251, 7.277074542897, 0.026378164067, 1.003638018018, 6.731585511038, -0.013498291468, 0.026378164067), ('base', 3, 0.004178272981, 7.902877533102, (3, 0, 24.0, 0.004610065309), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('bool', 4, 0.005571030641, 7.487840033823, (4, 1, 33.0, 0.0063388398), 0.028914625114, 0.006184502296, 7.260808926081, 0.010112547251, 1.001394700139, 6.74377371374, -0.001310088766, 0.010112547251, 7.24649859944, -0.00419777939, 0.999421051555, 6.732862933377, -0.012220869129, -0.00419777939), ('c', 6, 0.008356545961, 6.902877533102, (6, 3, 45.0, 0.008643872455), 0.039983649859, 0.008552038056, 7.260808926081, 0.010112547251, 1.001394700139, 6.744687273059, -0.000396529447, 0.010112547251, 7.252808988764, 0.002112609934, 1.000291366487, 6.731647477201, -0.013436325305, 0.002112609934), ('cand', 4, 0.005571030641, 7.487840033823, (4, 1, 28.0, 0.005378409527), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.24649859944, -0.00419777939, 0.999421051555, 6.732862933377, -0.012220869129, -0.00419777939), ('candidates', 4, 0.005571030641, 7.487840033823, (4, 0, 32.0, 0.006146753746), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.232492997199, -0.018203381631, 0.997489429886, 6.732862933377, -0.012220869129, -0.018203381631), ('check', 10, 0.013927576602, 6.165911938936, (10, 4, 80.0, 0.015366884364), 0.059524853427, 0.012731674411, 7.260808926081, 0.010112547251, 1.001394700139, 6.745788837085, 0.000705034578, 0.010112547251, 7.265536723164, 0.014840344334, 1.002046747451, 6.733029712319, -0.012054090187, 0.014840344334), ('checks', 43, 0.059888579387, 4.061575279121, (41, 31, 216.516666666667, 0.041589832245), 0.168602488154, 0.03606211289, 7.246861924686, -0.003834454144, 0.999471160569, 6.748804313737, 0.003720511231, -0.003834454144, 7.428148148148, 0.177451769318, 1.024473755354, 6.826936892481, 0.081853089975, 0.177451769318), ('colour', 7, 0.009749303621, 6.680485111765, (7, 2, 57.0, 0.010948905109), 0.045144729721, 0.009655933062, 7.246861924686, -0.003834454144, 0.999471160569, 6.745024197634, -5.9604872e-05, -0.003834454144, 7.248945147679, -0.001751231151, 0.999758474075, 6.731585511038, -0.013498291468, -0.001751231151), ('counts', 10, 0.013927576602, 6.165911938936, (10, 6, 70.0, 0.013446023819), 0.059524853427, 0.012731674411, 7.246861924686, -0.003834454144, 0.999471160569, 6.745788837085, 0.000705034578, -0.003834454144, 7.237288135593, -0.013408243237, 0.998150764763, 6.733029712319, -0.012054090187, -0.013408243237), ('detail', 10, 0.013927576602, 6.165911938936, (10, 3, 78.5, 0.015078755282), 0.059524853427, 0.012731674411, 7.232914923291, -0.017781455539, 0.997547620999, 6.745788837085, 0.000705034578, -0.017781455539, 7.251412429379, 0.000716050548, 1.000098756107, 6.733029712319, -0.012054090187, 0.000716050548), ('diffuse', 4, 0.005571030641, 7.487840033823, (4, 1, 31.5, 0.006050710718), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.24649859944, -0.00419777939, 0.999421051555, 6.732862933377, -0.012220869129, -0.00419777939), ('exc', 4, 0.005571030641, 7.487840033823, (4, 0, 37.0, 0.007107184018), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.232492997199, -0.018203381631, 0.997489429886, 6.732862933377, -0.012220869129, -0.018203381631), ('expected', 5, 0.006963788301, 7.165911938936, (5, 2, 38.333333333333, 0.007363298758), 0.03458935694, 0.007398261487, 7.246861924686, -0.003834454144, 0.999471160569, 6.74428212096, -0.000801681546, -0.003834454144, 7.270687237027, 0.019990858197, 1.002757094926, 6.732050926176, -0.01303287633, 0.019990858197), ('failed', 5, 0.006963788301, 7.165911938936, (5, 2, 40.0, 0.007683442182), 0.03458935694, 0.007398261487, 7.246861924686, -0.003834454144, 0.999471160569, 6.74428212096, -0.000801681546, -0.003834454144, 7.242636746143, -0.008059632687, 0.998888433294, 6.732050926176, -0.01303287633, -0.008059632687), ('found', 3, 0.004178272981, 7.902877533102, (3, 0, 27.0, 0.005186323473), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('g', 6, 0.008356545961, 6.902877533102, (6, 5, 25.333333333333, 0.004866180049), 0.039983649859, 0.008552038056, 7.260808926081, 0.010112547251, 1.001394700139, 6.744687273059, -0.000396529447, 0.010112547251, 7.238764044944, -0.011932333886, 0.998354318915, 6.731647477201, -0.013436325305, -0.011932333886), ('get', 4, 0.005571030641, 7.487840033823, (4, 2, 27.0, 0.005186323473), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.260504201681, 0.009807822851, 1.001352673224, 6.732862933377, -0.012220869129, 0.009807822851), ('group', 13, 0.018105849582, 5.787400315682, (12, 5, 98.0, 0.018824433346), 0.072631981547, 0.015535136798, 7.246861924686, -0.003834454144, 0.999471160569, 6.746341431773, 0.001257629266, -0.003834454144, 7.225531914894, -0.025164463936, 0.996529372819, 6.736382627783, -0.008701174723, -0.025164463936), ('help', 5, 0.006963788301, 7.165911938936, (5, 4, 28.333333333333, 0.005442438212), 0.03458935694, 0.007398261487, 7.246861924686, -0.003834454144, 0.999471160569, 6.74428212096, -0.000801681546, -0.003834454144, 7.256661991585, 0.005965612755, 1.00082276411, 6.732050926176, -0.01303287633, 0.005965612755), ('hint', 5, 0.006963788301, 7.165911938936, (5, 1, 41.0, 0.007875528237), 0.03458935694, 0.007398261487, 7.232914923291, -0.017781455539, 0.997547620999, 6.74428212096, -0.000801681546, -0.017781455539, 7.228611500701, -0.022084878129, 0.996954102479, 6.732050926176, -0.01303287633, -0.022084878129), ('is_file', 10, 0.013927576602, 6.165911938936, (10, 6, 61.5, 0.011813292355), 0.059524853427, 0.012731674411, 7.260808926081, 0.010112547251, 1.001394700139, 6.745788837085, 0.000705034578, 0.010112547251, 7.279661016949, 0.028964638119, 1.003994738796, 6.733029712319, -0.012054090187, 0.028964638119), ('join', 3, 0.004178272981, 7.902877533102, (3, 0, 29.0, 0.005570495582), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('len', 4, 0.005571030641, 7.487840033823, (4, 2, 26.333333333333, 0.005058266103), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.260504201681, 0.009807822851, 1.001352673224, 6.732862933377, -0.012220869129, 0.009807822851), ('line', 3, 0.004178272981, 7.902877533102, (3, 0, 30.0, 0.005762581637), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('lines', 6, 0.008356545961, 6.902877533102, (6, 1, 55.0, 0.010564733), 0.039983649859, 0.008552038056, 7.232914923291, -0.017781455539, 0.997547620999, 6.744687273059, -0.000396529447, -0.017781455539, 7.224719101124, -0.025977277706, 0.996417271342, 6.731647477201, -0.013436325305, -0.025977277706), ('link', 7, 0.009749303621, 6.680485111765, (7, 3, 52.0, 0.009988474837), 0.045144729721, 0.009655933062, 7.232914923291, -0.017781455539, 0.997547620999, 6.745024197634, -5.9604872e-05, -0.017781455539, 7.220815752461, -0.029880626369, 0.995878930132, 6.731585511038, -0.013498291468, -0.029880626369), ('list', 12, 0.016713091922, 5.902877533102, (12, 8, 65.5, 0.012581636573), 0.068382667174, 0.014626257835, 7.246861924686, -0.003834454144, 0.999471160569, 6.746173559913, 0.001089757407, -0.003834454144, 7.28611898017, 0.03542260134, 1.004885406793, 6.735083262681, -0.010000539825, 0.03542260134), ('m', 3, 0.004178272981, 7.902877533102, (3, 0, 30.0, 0.005762581637), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('matched', 6, 0.008356545961, 6.902877533102, (6, 2, 48.333333333333, 0.009284159303), 0.039983649859, 0.008552038056, 7.246861924686, -0.003834454144, 0.999471160569, 6.744687273059, -0.000396529447, -0.003834454144, 7.238764044944, -0.011932333886, 0.998354318915, 6.731647477201, -0.013436325305, -0.011932333886), ('minimum', 3, 0.004178272981, 7.902877533102, (3, 1, 25.0, 0.004802151364), 0.022887983066, 0.004895473597, 7.274755927476, 0.024059548646, 1.003318239709, 6.74308999687, -0.001993805636, 0.024059548646, 7.25034965035, -0.00034672848, 0.999952179975, 6.734185324556, -0.01089847795, -0.00034672848), ('missing', 4, 0.005571030641, 7.487840033823, (4, 0, 36.0, 0.006915097964), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.232492997199, -0.018203381631, 0.997489429886, 6.732862933377, -0.012220869129, -0.018203381631), ('model', 3, 0.004178272981, 7.902877533102, (3, 0, 27.0, 0.005186323473), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('name', 12, 0.016713091922, 5.902877533102, (12, 3, 97.25, 0.018680368805), 0.068382667174, 0.014626257835, 7.232914923291, -0.017781455539, 0.997547620999, 6.746173559913, 0.001089757407, -0.017781455539, 7.186968838527, -0.063727540303, 0.99121083866, 6.735083262681, -0.010000539825, -0.063727540303), ('ok', 5, 0.006963788301, 7.165911938936, (5, 0, 45.0, 0.008643872455), 0.03458935694, 0.007398261487, 7.246861924686, -0.003834454144, 0.999471160569, 6.74428212096, -0.000801681546, -0.003834454144, 7.228611500701, -0.022084878129, 0.996954102479, 6.732050926176, -0.01303287633, -0.022084878129), ('os', 3, 0.004178272981, 7.902877533102, (3, 0, 27.0, 0.005186323473), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('p', 4, 0.005571030641, 7.487840033823, (4, 1, 35.0, 0.006723011909), 0.028914625114, 0.006184502296, 7.260808926081, 0.010112547251, 1.001394700139, 6.74377371374, -0.001310088766, 0.010112547251, 7.24649859944, -0.00419777939, 0.999421051555, 6.732862933377, -0.012220869129, -0.00419777939), ('parser', 7, 0.009749303621, 6.680485111765, (7, 3, 51.666666666667, 0.009924446152), 0.045144729721, 0.009655933062, 7.246861924686, -0.003834454144, 0.999471160569, 6.745024197634, -5.9604872e-05, -0.003834454144, 7.263009845288, 0.012313466458, 1.001698246046, 6.731585511038, -0.013498291468, 0.012313466458), ('path', 10, 0.013927576602, 6.165911938936, (10, 4, 70.5, 0.013542066846), 0.059524853427, 0.012731674411, 7.246861924686, -0.003834454144, 0.999471160569, 6.745788837085, 0.000705034578, -0.003834454144, 7.237288135593, -0.013408243237, 0.998150764763, 6.733029712319, -0.012054090187, -0.013408243237), ('plugin', 4, 0.005571030641, 7.487840033823, (4, 1, 30.0, 0.005762581637), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.274509803922, 0.023813425091, 1.003284294894, 6.732862933377, -0.012220869129, 0.023813425091), ('print', 3, 0.004178272981, 7.902877533102, (3, 0, 30.0, 0.005762581637), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('proc', 8, 0.011142061281, 6.487840033823, (8, 4, 54.0, 0.010372646946), 0.050106161865, 0.01071712574, 7.246861924686, -0.003834454144, 0.999471160569, 6.745312630125, 0.000228827618, -0.003834454144, 7.259154929577, 0.008458550747, 1.001166584602, 6.731817504412, -0.013266298094, 0.008458550747), ('r', 7, 0.009749303621, 6.680485111765, (7, 5, 33.333333333333, 0.006402868485), 0.045144729721, 0.009655933062, 7.260808926081, 0.010112547251, 1.001394700139, 6.745024197634, -5.9604872e-05, 0.010112547251, 7.277074542897, 0.026378164067, 1.003638018018, 6.731585511038, -0.013498291468, 0.026378164067), ('readme', 3, 0.004178272981, 7.902877533102, (3, 0, 27.0, 0.005186323473), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('rel', 9, 0.012534818942, 6.317915032381, (9, 3, 65.25, 0.01253361506), 0.054893043072, 0.011740984002, 7.246861924686, -0.003834454144, 0.999471160569, 6.745564805114, 0.000481002608, -0.003834454144, 7.184767277856, -0.065929100974, 0.990907204284, 6.732308038576, -0.01277576393, -0.065929100974), ('returncode', 4, 0.005571030641, 7.487840033823, (4, 3, 22.5, 0.004321936227), 0.028914625114, 0.006184502296, 7.260808926081, 0.010112547251, 1.001394700139, 6.74377371374, -0.001310088766, 0.010112547251, 7.274509803922, 0.023813425091, 1.003284294894, 6.732862933377, -0.012220869129, 0.023813425091), ('rgb', 8, 0.011142061281, 6.487840033823, (7, 3, 54.5, 0.010468689973), 0.050106161865, 0.01071712574, 7.260808926081, 0.010112547251, 1.001394700139, 6.745312630125, 0.000228827618, 0.010112547251, 7.230985915493, -0.019710463337, 0.997281576512, 6.731817504412, -0.013266298094, -0.019710463337), ('root', 23, 0.032033426184, 4.964278077766, (23, 12, 159.5, 0.030637725701), 0.110226229975, 0.023576109655, 7.274755927476, 0.024059548646, 1.003318239709, 6.74752450437, 0.002440701863, 0.024059548646, 7.286330935252, 0.035634556422, 1.004914639168, 6.757046075386, 0.01196227288, 0.035634556422), ('run', 4, 0.005571030641, 7.487840033823, (4, 2, 28.5, 0.005474452555), 0.028914625114, 0.006184502296, 7.260808926081, 0.010112547251, 1.001394700139, 6.74377371374, -0.001310088766, 0.010112547251, 7.232492997199, -0.018203381631, 0.997489429886, 6.732862933377, -0.012220869129, -0.018203381631), ('s', 6, 0.008356545961, 6.902877533102, (6, 3, 45.0, 0.008643872455), 0.039983649859, 0.008552038056, 7.260808926081, 0.010112547251, 1.001394700139, 6.744687273059, -0.000396529447, 0.010112547251, 7.238764044944, -0.011932333886, 0.998354318915, 6.731647477201, -0.013436325305, -0.011932333886), ('shutil', 3, 0.004178272981, 7.902877533102, (3, 2, 18.0, 0.003457548982), 0.022887983066, 0.004895473597, 7.260808926081, 0.010112547251, 1.001394700139, 6.74308999687, -0.001993805636, 0.010112547251, 7.264335664336, 0.013639285506, 1.001881100075, 6.734185324556, -0.01089847795, 0.013639285506), ('spec', 4, 0.005571030641, 7.487840033823, (4, 0, 36.0, 0.006915097964), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.232492997199, -0.018203381631, 0.997489429886, 6.732862933377, -0.012220869129, -0.018203381631), ('st_size', 3, 0.004178272981, 7.902877533102, (3, 2, 16.5, 0.0031694199), 0.022887983066, 0.004895473597, 7.302649930265, 0.051953551435, 1.007165318849, 6.74308999687, -0.001993805636, 0.051953551435, 7.264335664336, 0.013639285506, 1.001881100075, 6.734185324556, -0.01089847795, 0.013639285506), ('stat', 3, 0.004178272981, 7.902877533102, (3, 2, 16.5, 0.0031694199), 0.022887983066, 0.004895473597, 7.302649930265, 0.051953551435, 1.007165318849, 6.74308999687, -0.001993805636, 0.051953551435, 7.264335664336, 0.013639285506, 1.001881100075, 6.734185324556, -0.01089847795, 0.013639285506), ('status', 5, 0.006963788301, 7.165911938936, (5, 2, 38.0, 0.007299270073), 0.03458935694, 0.007398261487, 7.232914923291, -0.017781455539, 0.997547620999, 6.74428212096, -0.000801681546, -0.017781455539, 7.228611500701, -0.022084878129, 0.996954102479, 6.732050926176, -0.01303287633, -0.022084878129), ('str', 21, 0.029247910864, 5.095522611044, (19, 6, 157.833333333333, 0.030317582277), 0.103302074872, 0.022095113344, 7.246861924686, -0.003834454144, 0.999471160569, 6.747337160717, 0.002253358211, -0.003834454144, 7.222381635581, -0.028314743249, 0.996094893267, 6.751958449588, 0.006874647082, -0.028314743249), ('strict', 4, 0.005571030641, 7.487840033823, (4, 1, 35.0, 0.006723011909), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.24649859944, -0.00419777939, 0.999421051555, 6.732862933377, -0.012220869129, -0.00419777939), ('subprocess', 4, 0.005571030641, 7.487840033823, (4, 0, 36.0, 0.006915097964), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.232492997199, -0.018203381631, 0.997489429886, 6.732862933377, -0.012220869129, -0.018203381631), ('tail', 3, 0.004178272981, 7.902877533102, (3, 0, 27.0, 0.005186323473), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('text', 5, 0.006963788301, 7.165911938936, (5, 1, 40.5, 0.007779485209), 0.03458935694, 0.007398261487, 7.232914923291, -0.017781455539, 0.997547620999, 6.74428212096, -0.000801681546, -0.017781455539, 7.228611500701, -0.022084878129, 0.996954102479, 6.732050926176, -0.01303287633, -0.022084878129), ('tool', 4, 0.005571030641, 7.487840033823, (4, 0, 36.0, 0.006915097964), 0.028914625114, 0.006184502296, 7.246861924686, -0.003834454144, 0.999471160569, 6.74377371374, -0.001310088766, -0.003834454144, 7.218487394958, -0.032208983872, 0.995557808217, 6.732862933377, -0.012220869129, -0.032208983872), ('tuple', 3, 0.004178272981, 7.902877533102, (3, 2, 16.833333333333, 0.003233448585), 0.022887983066, 0.004895473597, 7.260808926081, 0.010112547251, 1.001394700139, 6.74308999687, -0.001993805636, 0.010112547251, 7.25034965035, -0.00034672848, 0.999952179975, 6.734185324556, -0.01089847795, -0.00034672848), ('validator', 3, 0.004178272981, 7.902877533102, (3, 0, 27.0, 0.005186323473), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.222377622378, -0.028318756452, 0.996094339775, 6.734185324556, -0.01089847795, -0.028318756452), ('visual', 3, 0.004178272981, 7.902877533102, (3, 0, 27.0, 0.005186323473), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('visuals', 3, 0.004178272981, 7.902877533102, (3, 0, 29.0, 0.005570495582), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466), ('w', 3, 0.004178272981, 7.902877533102, (2, 2, 18.0, 0.003457548982), 0.022887983066, 0.004895473597, 7.260808926081, 0.010112547251, 1.001394700139, 6.74308999687, -0.001993805636, 0.010112547251, 7.25034965035, -0.00034672848, 0.999952179975, 6.734185324556, -0.01089847795, -0.00034672848), ('which', 3, 0.004178272981, 7.902877533102, (3, 2, 18.0, 0.003457548982), 0.022887983066, 0.004895473597, 7.260808926081, 0.010112547251, 1.001394700139, 6.74308999687, -0.001993805636, 0.010112547251, 7.264335664336, 0.013639285506, 1.001881100075, 6.734185324556, -0.01089847795, 0.013639285506), ('world', 8, 0.011142061281, 6.487840033823, (8, 3, 58.5, 0.011237034191), 0.050106161865, 0.01071712574, 7.260808926081, 0.010112547251, 1.001394700139, 6.745312630125, 0.000228827618, 0.010112547251, 7.245070422535, -0.005625956295, 0.999224080557, 6.731817504412, -0.013266298094, -0.005625956295), ('wrong', 3, 0.004178272981, 7.902877533102, (3, 0, 30.0, 0.005762581637), 0.022887983066, 0.004895473597, 7.246861924686, -0.003834454144, 0.999471160569, 6.74308999687, -0.001993805636, -0.003834454144, 7.236363636364, -0.014332742466, 0.998023259875, 6.734185324556, -0.01089847795, -0.014332742466)], (83, (-4.7809251e-05, -0.011932333886, -0.065929100974, 0.200398511681), (0.000870558375, -0.003834454144, -0.017781455539, 0.051953551435)), ((0, 44, 12, 8, 16, 3), ([], ['Optional', 'PASS', 'WARN', 'allow_unbuilt', 'arg', 'args', 'argv', 'base', 'candidates', 'counts', 'exc', 'found', 'g', 'group', 'hint', 'join', 'line', 'lines', 'link', 'm', 'matched', 'missing', 'model', 'name', 'ok', 'os', 'path', 'print', 'readme', 'rel', 'rgb', 'run', 's', 'spec', 'status', 'str', 'subprocess', 'tail', 'text', 'tool', 'validator', 'visual', 'visuals', 'wrong'], ['action', 'bool', 'cand', 'colour', 'diffuse', 'failed', 'minimum', 'p', 'strict', 'tuple', 'w', 'world'], ['FAIL', 'add_argument', 'c', 'detail', 'get', 'help', 'len', 'proc'], ['Path', 'attrib', 'b', 'check', 'expected', 'is_file', 'list', 'parser', 'plugin', 'r', 'returncode', 'root', 'shutil', 'st_size', 'stat', 'which'], ['Check', 'append', 'checks']), [('checks', 43, 4.061575279121, 216.516666666667, 0.177451769318, -0.003834454144), ('Check', 33, 4.443445914465, 146.216666666667, 0.200398511681, -0.003834454144), ('root', 23, 4.964278077766, 159.5, 0.035634556422, 0.024059548646), ('append', 22, 5.028408415186, 85.383333333333, 0.154476034963, 0.024059548646), ('str', 21, 5.095522611044, 157.833333333333, -0.028314743249, -0.003834454144), ('FAIL', 19, 5.239912520379, 136.666666666667, 0.008244965948, -0.003834454144), ('WARN', 14, 5.680485111765, 94.05, -0.014900924285, 0.010112547251), ('PASS', 13, 5.787400315682, 92.5, -0.025164463936, -0.017781455539), ('group', 13, 5.787400315682, 98.0, -0.025164463936, -0.003834454144), ('Path', 12, 5.902877533102, 74.5, 0.03542260134, -0.003834454144)], [('Optional', 3, 7.902877533102, 26.0, -0.014332742466, -0.003834454144), ('arg', 3, 7.902877533102, 20.0, -0.014332742466, -0.003834454144), ('argv', 3, 7.902877533102, 30.0, -0.014332742466, -0.003834454144), ('attrib', 3, 7.902877533102, 18.0, 0.013639285506, 0.010112547251), ('base', 3, 7.902877533102, 24.0, -0.014332742466, -0.003834454144), ('found', 3, 7.902877533102, 27.0, -0.014332742466, -0.003834454144), ('join', 3, 7.902877533102, 29.0, -0.014332742466, -0.003834454144), ('line', 3, 7.902877533102, 30.0, -0.014332742466, -0.003834454144), ('m', 3, 7.902877533102, 30.0, -0.014332742466, -0.003834454144), ('minimum', 3, 7.902877533102, 25.0, -0.00034672848, 0.024059548646)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-lzw inventory")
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
