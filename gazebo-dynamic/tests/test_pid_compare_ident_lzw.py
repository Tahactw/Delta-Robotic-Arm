import ast,collections,math,os,unittest
# Distinct case-sensitively; LZW dictionary-coding parse profile.
# Prefix rule: emission crossing k counted in first prefix >= its end position.
# Reset variant: continue current w only if one-symbol phrase, else reset w to its last symbol.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 3454, 7.333333333333, 0.652794217304, 1.097715798975, 0.910982606731, 307.466076350301, 393, 392, 539, 324, 0.824427480916, 69, 0.175572519084, 4, 277, 379, 1, 539, 3768, 314, 4239, 785, 3768, 314, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21, 6.743099787686, 393, 6.711252653928, 3149, 6.791932059448, 28, 6.700636942675, 8.636942675159, 9.097664543524, 9.743099787686, 8.755838641189, 7.48195329087), [(-70, 0.980136208854, 70), (-670, 0.837536372454, 670), (-614, 0.849065880039, 614), (-831, 0.806067677946, 831), (-1135, 0.75266942689, 1135), (298, 1.094423320659, -298), (255, 1.079712410128, -255), (298.0, 1.094423320659, -298.0), (138, 1.041616405308, -138), (-314, 0.916666666667, 314), (-314, 0.916666666667, 314), (307.466076350301, 1.097715798975, -307.466076350301), (305.466076350301, 1.097018512031, -305.466076350301), (293, 1.092692186017, -293), (278, 1.087531486146, -278), (-651.6363548885, 0.841282495925, 651.6363548885), (-10, 0.997113163972, 10), (261.481788252584, 1.0819045565, -261.481788252584), (208.074603928555, 1.064103322948, -208.074603928555), (498.866962991302, 1.168813707114, -498.866962991302), (-795, 0.812897152271, 795)], ([(1, 324, 0.824427480916), (2, 61, 0.155216284987), (3, 7, 0.017811704835), (4, 1, 0.002544529262)], [(1, 324), (2, 122), (3, 21), (4, 4)], (1.198473282443, 1.0, 0.458227262219, 1, 4), (8.788804071247, 9.0, 0.551359037818, 8, 10), (120.781170483461, 93.0, 115.135600778251, 0, 509), [(2, 323, 0.823979591837), (3, 61, 0.155612244898), (4, 7, 0.017857142857), (5, 1, 0.002551020408)], [(8, 110, 0.27989821883), (9, 256, 0.651399491094), (10, 27, 0.068702290076)], ('float', 'x', 'x', 'r'), True), [(1, 1, 62, ('insert',), 1, 8, 8, 147), (2, 2, 96, ('path',), 1, 8, 16, 148), (3, 3, 131, ('sys',), 1, 8, 24, 149), (4, 4, 38, ('dirname',), 1, 8, 32, 150), (5, 5, 96, ('path',), 1, 8, 40, 151), (6, 6, 90, ('os',), 1, 8, 48, 152), (7, 7, 16, ('__file__',), 1, 8, 56, 153), (8, 8, 9, ('KP',), 1, 8, 64, 154), (9, 9, 7, ('KD',), 1, 8, 72, 155), (10, 10, 8, ('KI_PID',), 1, 8, 80, 156)], [(384, 459, 446, ('join', 'path'), 2, 10, 3364, 530), (385, 461, 405, ('os', 'out_dir'), 2, 10, 3374, 531), (386, 463, 25, ('args',), 1, 10, 3384, 532), (387, 464, 39, ('dpi',), 1, 10, 3394, 533), (388, 465, 103, ('print',), 1, 10, 3404, 534), (389, 466, 41, ('dumps',), 1, 10, 3414, 535), (390, 467, 451, ('json', 'out'), 2, 10, 3424, 536), (391, 469, 60, ('indent',), 1, 10, 3434, 537), (392, 470, 17, ('__name__',), 1, 10, 3444, 538), (393, 471, 81, ('main',), 1, 10, 3454, 539)], ((147, ('insert', 'path'), 2, 1), (148, ('path', 'sys'), 2, 2), (149, ('sys', 'dirname'), 2, 3), (150, ('dirname', 'path'), 2, 4), (151, ('path', 'os'), 2, 5), (152, ('os', '__file__'), 2, 6), (153, ('__file__', 'KP'), 2, 7), (154, ('KP', 'KD'), 2, 8), (155, ('KD', 'KI_PID'), 2, 9), (156, ('KI_PID', 'DAMPING'), 2, 10)), ((529, ('fig', 'join'), 2, 383), (530, ('join', 'path', 'os'), 3, 384), (531, ('os', 'out_dir', 'args'), 3, 385), (532, ('args', 'dpi'), 2, 386), (533, ('dpi', 'print'), 2, 387), (534, ('print', 'dumps'), 2, 388), (535, ('dumps', 'json'), 2, 389), (536, ('json', 'out', 'indent'), 3, 390), (537, ('indent', '__name__'), 2, 391), (538, ('__name__', 'main'), 2, 392)), [(1, 1, 8, 8.0, 0.0, 0.0), (2, 2, 16, 8.0, 0.0, 1.0), (4, 4, 32, 8.0, 0.0, 1.0), (8, 8, 64, 8.0, 0.0, 1.0), (16, 16, 128, 8.0, 0.0, 1.0), (32, 32, 256, 8.0, 0.0, 1.0), (64, 59, 472, 7.375, -0.625, 0.921875), (128, 118, 952, 7.4375, 0.0625, 1.008474576271), (256, 222, 1888, 7.375, -0.0625, 0.991596638655), (471, 393, 3454, 7.333333333333, -0.041666666667, 0.994350282486)], [(8.343949044586, 393, 539, 1.010615711253, 1.137811233353, 1), (6.675159235669, 393, 539, -0.658174097665, 0.910248986682, 1), (5.64118895966, 393, 539, -1.692144373673, 0.769253039954, 1), (7.660297239915, 451, 256, 0.326963906582, 1.044585987261, 1), (7.276008492569, 393, 512, -0.057324840764, 0.992182976259, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.014861995754, 413, 229, -0.31847133758, 0.95657209033, 1), (7.286624203822, 397, 177, -0.046709129512, 0.993630573248, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.337579617834, 393, 539, 0.004246284501, 1.000579038796, 1), (7.418259023355, 397, 543, 0.084925690021, 1.011580775912, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.333333333333, 393, 539, 0.0, 1.0, 1), (7.205944798301, 387, 533, -0.127388535032, 0.982628836132, 1), (6.696390658174, 372, 467, -0.636942675159, 0.91314418066, 1), (6.770883054893, 337, 431, -0.562450278441, 0.923302234758, 1), (6.696390658174, 372, 467, -0.636942675159, 0.91314418066, 1), (5.978768577495, 325, 472, -1.354564755839, 0.815286624204, 1), (7.273885350318, 390, 537, -0.059447983015, 0.991893456862, 1), (7.40127388535, 396, 543, 0.067940552017, 1.00926462073, 1)], 0.589523980963135, [], [(7.343220338983, 0.00988700565, 1.001348228043), (7.323404255319, -0.009929078014, 0.998646034816)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (5.186094828648, 6.069084867578, 5.986672463944, 6.306020528024, 6.753402147749, 4.644527604771, 4.707808557561, 19.408121055678, 4.651885855096, 2182.720471583268, 4.673960606069, 272.406841960059, 6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.801414174841, 1.11996250017, 0.148619957537, 1.020266357846, 12.800411977501), (2.07529952516, 1.310648510414, 1.422505307856, 1.193977996526, 33.147266086247), (1.95640355913, 1.292851149458, 1.303609341826, 1.177764910249, 31.248226369431), (2.417125427495, 1.361815923163, 1.764331210191, 1.240590619572, 38.607005272094), (3.062560671657, 1.458430168354, 2.409766454352, 1.328604516503, 48.916078020526), (0.020097826646, 1.003008413887, -0.632696390658, 0.913723219456, 0.321008124136), (0.111392943419, 1.016674244621, -0.541401273885, 0.926172553561, 1.779199335263), (21.319460883971, 4.191278505176, 20.666666666667, 3.818181818182, 340.520408822375), (0.030713537899, 1.004597463972, -0.622080679406, 0.915170816445, 0.490565241709), (3142.319460883971, 471.369143314255, 3141.666666666667, 429.409090909091, 50190.00777243923), (0.062560671657, 1.009364614228, -0.590233545648, 0.919513607412, 0.999236594428), (386.319460883971, 58.827587590506, 385.666666666667, 53.590909090909, 6170.402782330915), (2.03631089435, 1.304812360048, 1.383516677046, 1.188661365052, 32.5245287396), (14.319460883971, 3.143458878882, 13.666666666667, 2.863636363636, 228.714445494814), (0.67402563981, 1.100893899145, 0.021231422505, 1.002895193978, 10.765726566626), (-5.761218521549, 0.137611737393, -6.414012738854, 0.125361899247, -92.019798106057), (0.097631184921, 1.014614267385, -0.555163032383, 0.92429595013, 1.559392668698), (0.211022234441, 1.031587605547, -0.441771982863, 0.939758365973, 3.370506315031), (-4.72300196104, 0.293020835743, -5.375796178344, 0.266936884771, -75.437112007429), (-0.406371309217, 0.939170880949, -1.059165526521, 0.855568337293, -6.490676527949), (-5.850030641453, 0.124317582781, -6.502824858757, 0.113251155624, -93.438330194769), (2.340692306476, 1.350374762549, 1.687898089172, 1.230167921251, 37.386194025569), (-1.401805974009, 0.790165741168, -2.054600191313, 0.719827246639, -22.390038188911), (0.020097826646, 1.003008413887, -0.632696390658, 0.913723219456, 0.321008124136), (-6.660441289383, 0.003008413887, -7.313235506687, 0.002740612724, -106.382436363733), (0.359800586731, 1.053858016618, -0.292993630573, 0.960046323104, 5.746835886469), (1.319460883971, 1.197508144336, 0.666666666667, 1.090909090909, 21.074799315058), (0.0, 1.0, -0.652794217304, 0.910982606731, 0.0), (0.004246284501, 1.000635620034, -0.648547932803, 0.911561645527, 0.067822847029), (0.511115333778, 1.076508096862, -0.141678883526, 0.980680152246, 8.163677466366), (-0.68696923549, 0.897168593199, -1.339763452795, 0.81730498371, -10.972465307198), (0.293366919456, 1.043913659416, -0.359427297848, 0.950987186657, 4.685738719751), (-0.194147930854, 0.97093828395, -0.846942148158, 0.884507888888, -3.100985205304), (0.184701840492, 1.027647744783, -0.468092376812, 0.936169221344, 2.950109600651), (0.094970887194, 1.014216051361, -0.55782333011, 0.923933182258, 1.516901647258), (0.0, 1.0, -0.652794217304, 0.910982606731, 0.0), (0.167156380737, 1.025021390914, -0.485637836567, 0.93377665865, 2.669868596382), (-0.528159700629, 0.920940557123, -1.180953917933, 0.838960829373, -8.435914874227), (0.369726898004, 1.055343871442, -0.2830673193, 0.961399911004, 5.905381714205), (-0.201175666464, 0.969886312621, -0.853969883768, 0.883549561304, -3.213234169575), (0.047923549253, 1.007173605067, -0.604870668051, 0.917517636175, 0.765448370049), (-0.054750609422, 0.991804462414, -0.707544826726, 0.903516614537, -0.874492089886), (-0.187221477956, 0.971975094419, -0.84001569526, 0.885452405192, -2.990353956927), (0.234595678216, 1.035116279411, -0.418198539088, 0.942972926488, 3.747027970772), (0.223602416104, 1.033470714297, -0.4291918012, 0.941473845291, 3.57144050498), (0.202547144894, 1.030318981953, -0.45024707241, 0.938602671944, 3.235139807732), (0.309166334236, 1.0462786504, -0.343627883068, 0.953141652309, 4.938091403963), (0.258236513792, 1.038655041054, -0.394557703512, 0.946196676794, 4.124626027272), (0.325021341142, 1.048651962888, -0.327772876162, 0.955303698705, 5.191332021197), (-6.61793064872, 0.009371768688, -7.270724866024, 0.008537518269, -105.703444487869), (0.32299278514, 1.048348311346, -0.329801432164, 0.955027077432, 5.158931355778), (-6.660801648883, 0.002954472207, -7.313595866188, 0.002691472793, -106.388192126743), (-5.257581542286, 0.21300041045, -5.91037575959, 0.194039669147, -83.975567015498), (-0.488853417947, 0.926824256328, -1.141647635251, 0.844320777011, -7.808103902784), (-6.625404273702, 0.00825305284, -7.278198491006, 0.00751838759, -105.822815322258)], [(86.674731810364, 1.844986645807, 27.980105613456, 1.173498629238), (84.606549992182, 1.824824068076, 25.911923795274, 1.1606742777), (105.071742243639, 2.024337972477, 46.377116046731, 1.287574542187), (161.065836104842, 2.570220960155, 102.371209907935, 1.634781899606), (116.089876458517, 2.131753087342, 57.39525026161, 1.355895627513), (74.424731810364, 1.725562146938, 15.730105613456, 1.097539008587), (74.424731810364, 1.725562146938, 15.730105613456, 1.097539008587), (96.314328413336, 1.938962482021, 37.619702216429, 1.233271698723), (116.297198720966, 2.133774259366, 57.602572524058, 1.357181188362), (69.24632439307, 1.675078170549, 10.551698196163, 1.06542881569), (62.66816856454, 1.610948132728, 3.973542367633, 1.024639083338), (-78.854168893791, 0.231255542535, -137.548795090699, 0.147089445219), (-95.80186572915, 0.066033485264, -154.496491926058, 0.042000414809), (-102.263166278808, 0.003042662392, -160.957792475716, 0.001935276959)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.134626519977, 0.134626519977, 8.942307692308, 281.942307692308, 8.942307692308), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.142298784019, 0.276925303995, 7.6796875, 176.4375, 7.6796875), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.152721482339, 0.429646786335, 7.644927536232, 173.521739130435, 7.644927536232), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.106108859294, 0.535755645628, 7.635416666667, 214.75, 7.635416666667), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.037348002316, 0.573103647944, 6.45, 25.5, 6.45), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.108569774175, 0.681673422119, 7.8125, 174.5, 7.8125), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.039302258251, 0.720975680371, 6.464285714286, 180.0, 6.464285714286), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.069195136074, 0.790170816445, 7.46875, 105.75, 7.46875), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.066155182397, 0.856325998842, 6.347222222222, 217.5, 6.347222222222), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.856325998842, 0.0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.143674001158, 1.0, 6.126543209877, 120.0, 6.126543209877)], [('DT', 6, 0.012738853503, 6.294620748892, (6, 1, 46.0, 0.013317892299), 0.055580874201, 0.012002961166, 7.348936170213, 0.015602836879, 1.002127659574, 6.68109215425, 0.000553038221, 0.015602836879, 7.316129032258, -0.017204301075, 0.997653958944, 6.667022364246, -0.013516751783, -0.017204301075), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (3, 0, 24.0, 0.006948465547), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('KD', 3, 0.006369426752, 7.294620748892, (3, 2, 16.5, 0.004777070064), 0.032205387295, 0.006954910634, 7.348936170213, 0.015602836879, 1.002127659574, 6.678655458446, -0.001883657583, 0.015602836879, 7.333333333333, 0.0, 1.0, 6.667384165276, -0.013154950753, 0.0), ('KI_PID', 3, 0.006369426752, 7.294620748892, (3, 0, 26.0, 0.007527504343), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('KP', 3, 0.006369426752, 7.294620748892, (3, 2, 16.5, 0.004777070064), 0.032205387295, 0.006954910634, 7.348936170213, 0.015602836879, 1.002127659574, 6.678655458446, -0.001883657583, 0.015602836879, 7.333333333333, 0.0, 1.0, 6.667384165276, -0.013154950753, 0.0), ('Q_START', 4, 0.008492569002, 6.879583249613, (4, 2, 24.5, 0.007093225246), 0.040497356543, 0.00874560188, 7.348936170213, 0.015602836879, 1.002127659574, 6.679698490352, -0.000840625677, 0.015602836879, 7.34903640257, 0.015703069236, 1.002141327623, 6.66652973132, -0.014009384709, 0.015703069236), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (5, 3, 30.0, 0.008685581934), 0.04825286817, 0.010420442483, 7.348936170213, 0.015602836879, 1.002127659574, 6.680474081792, -6.5034237e-05, 0.015602836879, 7.364806866953, 0.031473533619, 1.004291845494, 6.666460508509, -0.01407860752, 0.031473533619), ('T_END', 3, 0.006369426752, 7.294620748892, (3, 1, 21.0, 0.006079907354), 0.032205387295, 0.006954910634, 7.348936170213, 0.015602836879, 1.002127659574, 6.678655458446, -0.001883657583, 0.015602836879, 7.333333333333, 0.0, 1.0, 6.667384165276, -0.013154950753, 0.0), ('_', 15, 0.031847133758, 4.972692654004, (13, 10, 84.5, 0.024464389114), 0.109770952004, 0.023705573059, 7.327659574468, -0.005673758865, 0.999226305609, 6.684071421262, 0.003532305233, -0.005673758865, 7.394736842105, 0.061403508772, 1.008373205742, 6.690025040516, 0.009485924487, 0.061403508772), ('abs', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007817023741), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('ap', 4, 0.008492569002, 6.879583249613, (4, 1, 31.5, 0.009119861031), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.327623126338, -0.005710206995, 0.99922133541, 6.66652973132, -0.014009384709, -0.005710206995), ('args', 6, 0.012738853503, 6.294620748892, (6, 1, 50.5, 0.014620729589), 0.055580874201, 0.012002961166, 7.327659574468, -0.005673758865, 0.999226305609, 6.68109215425, 0.000553038221, -0.005673758865, 7.316129032258, -0.017204301075, 0.997653958944, 6.667022364246, -0.013516751783, -0.017204301075), ('ax', 3, 0.006369426752, 7.294620748892, (3, 0, 30.0, 0.008685581934), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('axes', 9, 0.019108280255, 5.70965824817, (9, 7, 51.0, 0.014765489288), 0.075623570382, 0.016331279268, 7.327659574468, -0.005673758865, 0.999226305609, 6.682430857406, 0.001891741376, -0.005673758865, 7.363636363636, 0.030303030303, 1.004132231405, 6.671618171492, -0.008920944537, 0.030303030303), ('bench', 4, 0.008492569002, 6.879583249613, (4, 0, 36.0, 0.010422698321), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.284796573876, -0.048536759458, 0.993381350983, 6.66652973132, -0.014009384709, -0.048536759458), ('c', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007817023741), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('col', 9, 0.019108280255, 5.70965824817, (9, 6, 56.5, 0.016357845976), 0.075623570382, 0.016331279268, 7.327659574468, -0.005673758865, 0.999226305609, 6.682430857406, 0.001891741376, -0.005673758865, 7.385281385281, 0.051948051948, 1.007083825266, 6.671618171492, -0.008920944537, 0.051948051948), ('ctl', 5, 0.010615711253, 6.557655154725, (5, 1, 37.0, 0.010712217719), 0.04825286817, 0.010420442483, 7.327659574468, -0.005673758865, 0.999226305609, 6.680474081792, -6.5034237e-05, -0.005673758865, 7.321888412017, -0.011444921316, 0.998439328911, 6.666460508509, -0.01407860752, -0.011444921316), ('default', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007817023741), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('e', 7, 0.014861995754, 6.072228327555, (7, 3, 48.0, 0.013896931094), 0.062553366486, 0.013508704919, 7.348936170213, 0.015602836879, 1.002127659574, 6.681606143442, 0.001067027413, 0.015602836879, 7.331896551724, -0.001436781609, 0.999804075235, 6.668113963956, -0.012425152073, -0.001436781609), ('err', 3, 0.006369426752, 7.294620748892, (3, 0, 24.0, 0.006948465547), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.290598290598, -0.042735042735, 0.994172494172, 6.667384165276, -0.013154950753, -0.042735042735), ('f', 6, 0.012738853503, 6.294620748892, (6, 1, 49.5, 0.014331210191), 0.055580874201, 0.012002961166, 7.327659574468, -0.005673758865, 0.999226305609, 6.68109215425, 0.000553038221, -0.005673758865, 7.316129032258, -0.017204301075, 0.997653958944, 6.667022364246, -0.013516751783, -0.017204301075), ('fig', 4, 0.008492569002, 6.879583249613, (4, 0, 39.0, 0.011291256514), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.306209850107, -0.027123483226, 0.996301343196, 6.66652973132, -0.014009384709, -0.027123483226), ('float', 7, 0.014861995754, 6.072228327555, (7, 6, 30.75, 0.008902721482), 0.062553366486, 0.013508704919, 7.348936170213, 0.015602836879, 1.002127659574, 6.681606143442, 0.001067027413, 0.015602836879, 7.353448275862, 0.020114942529, 1.002742946708, 6.668113963956, -0.012425152073, 0.020114942529), ('gazebo', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007817023741), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('inertia', 4, 0.008492569002, 6.879583249613, (4, 0, 33.0, 0.009554140127), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.284796573876, -0.048536759458, 0.993381350983, 6.66652973132, -0.014009384709, -0.048536759458), ('join', 3, 0.006369426752, 7.294620748892, (3, 2, 18.5, 0.005356108859), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('k', 4, 0.008492569002, 6.879583249613, (4, 1, 29.5, 0.008540822235), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.327623126338, -0.005710206995, 0.99922133541, 6.66652973132, -0.014009384709, -0.005710206995), ('key', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007817023741), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.290598290598, -0.042735042735, 0.994172494172, 6.667384165276, -0.013154950753, -0.042735042735), ('ki', 8, 0.016985138004, 5.879583249613, (8, 3, 55.5, 0.016068326578), 0.069221512566, 0.014948723624, 7.370212765957, 0.036879432624, 1.00502901354, 6.682046156411, 0.001507040382, 0.036879432624, 7.347732181425, 0.014398848092, 1.001963479285, 6.669663659895, -0.010875456134, 0.014398848092), ('label', 4, 0.008492569002, 6.879583249613, (4, 1, 31.5, 0.009119861031), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.327623126338, -0.005710206995, 0.99922133541, 6.66652973132, -0.014009384709, -0.005710206995), ('len', 8, 0.016985138004, 5.879583249613, (8, 3, 58.5, 0.016936884771), 0.069221512566, 0.014948723624, 7.327659574468, -0.005673758865, 0.999226305609, 6.682046156411, 0.001507040382, -0.005673758865, 7.304535637149, -0.028797696184, 0.996073041429, 6.669663659895, -0.010875456134, -0.028797696184), ('math', 6, 0.012738853503, 6.294620748892, (6, 3, 38.0, 0.011001737116), 0.055580874201, 0.012002961166, 7.348936170213, 0.015602836879, 1.002127659574, 6.68109215425, 0.000553038221, 0.015602836879, 7.316129032258, -0.017204301075, 0.997653958944, 6.667022364246, -0.013516751783, -0.017204301075), ('max', 8, 0.016985138004, 5.879583249613, (8, 1, 66.5, 0.019253039954), 0.069221512566, 0.014948723624, 7.327659574468, -0.005673758865, 0.999226305609, 6.682046156411, 0.001507040382, -0.005673758865, 7.282937365011, -0.050395968323, 0.993127822501, 6.669663659895, -0.010875456134, -0.050395968323), ('name', 6, 0.012738853503, 6.294620748892, (6, 2, 45.0, 0.013028372901), 0.055580874201, 0.012002961166, 7.327659574468, -0.005673758865, 0.999226305609, 6.68109215425, 0.000553038221, -0.005673758865, 7.337634408602, 0.004301075269, 1.000586510264, 6.667022364246, -0.013516751783, 0.004301075269), ('open', 3, 0.006369426752, 7.294620748892, (3, 1, 22.5, 0.00651418645), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('os', 5, 0.010615711253, 6.557655154725, (5, 3, 29.5, 0.008540822235), 0.04825286817, 0.010420442483, 7.327659574468, -0.005673758865, 0.999226305609, 6.680474081792, -6.5034237e-05, -0.005673758865, 7.343347639485, 0.010014306152, 1.001365587202, 6.666460508509, -0.01407860752, 0.010014306152), ('out', 3, 0.006369426752, 7.294620748892, (3, 1, 23.0, 0.006658946149), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.333333333333, 0.0, 1.0, 6.667384165276, -0.013154950753, 0.0), ('out_dir', 4, 0.008492569002, 6.879583249613, (4, 3, 21.5, 0.006224667053), 0.040497356543, 0.00874560188, 7.348936170213, 0.015602836879, 1.002127659574, 6.679698490352, -0.000840625677, 0.015602836879, 7.327623126338, -0.005710206995, 0.99922133541, 6.66652973132, -0.014009384709, -0.005710206995), ('p', 12, 0.025477707006, 5.294620748892, (12, 4, 80.0, 0.023161551824), 0.093501947624, 0.020192202127, 7.327659574468, -0.005673758865, 0.999226305609, 6.683359532279, 0.00282041625, -0.005673758865, 7.302832244009, -0.030501089325, 0.995840760547, 6.679539369755, -0.000999746274, -0.030501089325), ('path', 9, 0.019108280255, 5.70965824817, (9, 4, 60.0, 0.017371163868), 0.075623570382, 0.016331279268, 7.327659574468, -0.005673758865, 0.999226305609, 6.682430857406, 0.001891741376, -0.005673758865, 7.320346320346, -0.012987012987, 0.998229043684, 6.671618171492, -0.008920944537, -0.012987012987), ('payload', 6, 0.012738853503, 6.294620748892, (6, 0, 54.0, 0.015634047481), 0.055580874201, 0.012002961166, 7.327659574468, -0.005673758865, 0.999226305609, 6.68109215425, 0.000553038221, -0.005673758865, 7.294623655914, -0.038709677419, 0.994721407625, 6.667022364246, -0.013516751783, -0.038709677419), ('payload_kg', 5, 0.010615711253, 6.557655154725, (5, 2, 32.5, 0.009409380428), 0.04825286817, 0.010420442483, 7.348936170213, 0.015602836879, 1.002127659574, 6.680474081792, -6.5034237e-05, 0.015602836879, 7.343347639485, 0.010014306152, 1.001365587202, 6.666460508509, -0.01407860752, 0.010014306152), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (3, 1, 20.0, 0.005790387956), 0.032205387295, 0.006954910634, 7.348936170213, 0.015602836879, 1.002127659574, 6.678655458446, -0.001883657583, 0.015602836879, 7.333333333333, 0.0, 1.0, 6.667384165276, -0.013154950753, 0.0), ('q', 6, 0.012738853503, 6.294620748892, (6, 1, 45.5, 0.0131731326), 0.055580874201, 0.012002961166, 7.348936170213, 0.015602836879, 1.002127659574, 6.68109215425, 0.000553038221, 0.015602836879, 7.316129032258, -0.017204301075, 0.997653958944, 6.667022364246, -0.013516751783, -0.017204301075), ('qd', 6, 0.012738853503, 6.294620748892, (6, 1, 46.5, 0.013462651998), 0.055580874201, 0.012002961166, 7.348936170213, 0.015602836879, 1.002127659574, 6.68109215425, 0.000553038221, 0.015602836879, 7.294623655914, -0.038709677419, 0.994721407625, 6.667022364246, -0.013516751783, -0.038709677419), ('qdes', 3, 0.006369426752, 7.294620748892, (3, 0, 25.0, 0.007237984945), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('qq', 4, 0.008492569002, 6.879583249613, (4, 2, 27.0, 0.007817023741), 0.040497356543, 0.00874560188, 7.348936170213, 0.015602836879, 1.002127659574, 6.679698490352, -0.000840625677, 0.015602836879, 7.370449678801, 0.037116345468, 1.005061319836, 6.66652973132, -0.014009384709, 0.037116345468), ('r', 18, 0.03821656051, 4.70965824817, (16, 11, 107.25, 0.031050955414), 0.124757439597, 0.026941978229, 7.327659574468, -0.005673758865, 0.999226305609, 6.684648850409, 0.00410973438, -0.005673758865, 7.377483443709, 0.044150110375, 1.006020469597, 6.70263625353, 0.022097137501, 0.044150110375), ('rows', 18, 0.03821656051, 4.70965824817, (18, 6, 130.0, 0.037637521714), 0.124757439597, 0.026941978229, 7.327659574468, -0.005673758865, 0.999226305609, 6.684648850409, 0.00410973438, -0.005673758865, 7.333333333333, 0.0, 1.0, 6.70263625353, 0.022097137501, 0.0), ('run_step', 3, 0.006369426752, 7.294620748892, (3, 2, 17.0, 0.004921829763), 0.032205387295, 0.006954910634, 7.348936170213, 0.015602836879, 1.002127659574, 6.678655458446, -0.001883657583, 0.015602836879, 7.333333333333, 0.0, 1.0, 6.667384165276, -0.013154950753, 0.0), ('series', 3, 0.006369426752, 7.294620748892, (3, 1, 22.5, 0.00651418645), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('sqrt', 3, 0.006369426752, 7.294620748892, (3, 2, 16.5, 0.004777070064), 0.032205387295, 0.006954910634, 7.348936170213, 0.015602836879, 1.002127659574, 6.678655458446, -0.001883657583, 0.015602836879, 7.333333333333, 0.0, 1.0, 6.667384165276, -0.013154950753, 0.0), ('ss', 3, 0.006369426752, 7.294620748892, (3, 0, 27.0, 0.007817023741), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('stats', 4, 0.008492569002, 6.879583249613, (4, 2, 25.5, 0.007382744644), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.306209850107, -0.027123483226, 0.996301343196, 6.66652973132, -0.014009384709, -0.027123483226), ('sum', 7, 0.014861995754, 6.072228327555, (7, 1, 57.0, 0.016502605675), 0.062553366486, 0.013508704919, 7.327659574468, -0.005673758865, 0.999226305609, 6.681606143442, 0.001067027413, -0.005673758865, 7.288793103448, -0.044540229885, 0.993926332288, 6.668113963956, -0.012425152073, -0.044540229885), ('t', 9, 0.019108280255, 5.70965824817, (8, 4, 61.0, 0.017660683266), 0.075623570382, 0.016331279268, 7.327659574468, -0.005673758865, 0.999226305609, 6.682430857406, 0.001891741376, -0.005673758865, 7.341991341991, 0.008658008658, 1.001180637544, 6.671618171492, -0.008920944537, 0.008658008658), ('tau', 8, 0.016985138004, 5.879583249613, (8, 2, 58.5, 0.016936884771), 0.069221512566, 0.014948723624, 7.327659574468, -0.005673758865, 0.999226305609, 6.682046156411, 0.001507040382, -0.005673758865, 7.304535637149, -0.028797696184, 0.996073041429, 6.669663659895, -0.010875456134, -0.028797696184), ('taus', 4, 0.008492569002, 6.879583249613, (4, 0, 36.0, 0.010422698321), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.306209850107, -0.027123483226, 0.996301343196, 6.66652973132, -0.014009384709, -0.027123483226), ('tip', 3, 0.006369426752, 7.294620748892, (3, 1, 20.0, 0.005790387956), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.311965811966, -0.021367521368, 0.997086247086, 6.667384165276, -0.013154950753, -0.021367521368), ('track', 4, 0.008492569002, 6.879583249613, (4, 1, 31.5, 0.009119861031), 0.040497356543, 0.00874560188, 7.327659574468, -0.005673758865, 0.999226305609, 6.679698490352, -0.000840625677, -0.005673758865, 7.306209850107, -0.027123483226, 0.996301343196, 6.66652973132, -0.014009384709, -0.027123483226), ('w', 3, 0.006369426752, 7.294620748892, (3, 1, 22.5, 0.00651418645), 0.032205387295, 0.006954910634, 7.327659574468, -0.005673758865, 0.999226305609, 6.678655458446, -0.001883657583, -0.005673758865, 7.333333333333, 0.0, 1.0, 6.667384165276, -0.013154950753, 0.0), ('x', 18, 0.03821656051, 4.70965824817, (15, 13, 94.5, 0.027359583092), 0.124757439597, 0.026941978229, 7.327659574468, -0.005673758865, 0.999226305609, 6.684648850409, 0.00410973438, -0.005673758865, 7.399558498896, 0.066225165563, 1.009030704395, 6.70263625353, 0.022097137501, 0.066225165563)], (63, (-0.008859906301, -0.017204301075, -0.050395968323, 0.066225165563), (0.000742992232, -0.005673758865, -0.005673758865, 0.036879432624)), ((0, 35, 5, 11, 12, 0), ([], ['DT', 'INTEGRAL_CLAMP', 'KI_PID', 'abs', 'args', 'ax', 'bench', 'c', 'ctl', 'default', 'err', 'f', 'fig', 'gazebo', 'inertia', 'join', 'key', 'len', 'math', 'max', 'open', 'p', 'path', 'payload', 'q', 'qd', 'qdes', 'series', 'ss', 'stats', 'sum', 'tau', 'taus', 'tip', 'track'], ['ap', 'e', 'k', 'label', 'out_dir'], ['KD', 'KP', 'T_END', 'name', 'out', 'plant_coeffs', 'rows', 'run_step', 'sqrt', 't', 'w'], ['Q_START', 'Q_STEP', '_', 'axes', 'col', 'float', 'ki', 'os', 'payload_kg', 'qq', 'r', 'x'], []), [('r', 18, 4.70965824817, 107.25, 0.044150110375, -0.005673758865), ('rows', 18, 4.70965824817, 130.0, 0.0, -0.005673758865), ('x', 18, 4.70965824817, 94.5, 0.066225165563, -0.005673758865), ('_', 15, 4.972692654004, 84.5, 0.061403508772, -0.005673758865), ('p', 12, 5.294620748892, 80.0, -0.030501089325, -0.005673758865), ('axes', 9, 5.70965824817, 51.0, 0.030303030303, -0.005673758865), ('col', 9, 5.70965824817, 56.5, 0.051948051948, -0.005673758865), ('path', 9, 5.70965824817, 60.0, -0.012987012987, -0.005673758865), ('t', 9, 5.70965824817, 61.0, 0.008658008658, -0.005673758865), ('ki', 8, 5.879583249613, 55.5, 0.014398848092, 0.036879432624)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 24.0, -0.021367521368, -0.005673758865), ('KD', 3, 7.294620748892, 16.5, 0.0, 0.015602836879), ('KI_PID', 3, 7.294620748892, 26.0, -0.021367521368, -0.005673758865), ('KP', 3, 7.294620748892, 16.5, 0.0, 0.015602836879), ('T_END', 3, 7.294620748892, 21.0, 0.0, 0.015602836879), ('abs', 3, 7.294620748892, 27.0, -0.021367521368, -0.005673758865), ('ax', 3, 7.294620748892, 30.0, -0.021367521368, -0.005673758865), ('c', 3, 7.294620748892, 27.0, -0.021367521368, -0.005673758865), ('default', 3, 7.294620748892, 27.0, -0.021367521368, -0.005673758865), ('err', 3, 7.294620748892, 24.0, -0.042735042735, -0.005673758865)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-lzw inventory")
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
