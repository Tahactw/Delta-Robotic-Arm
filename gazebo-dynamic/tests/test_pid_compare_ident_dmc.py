import ast,collections,math,os,unittest
# Distinct case-sensitively; dynamic Markov compression profile.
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
 base=Bdmc0/N if N else 0.0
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
 S=len(states0)
 visits=[st[6] for st in states0]
 def stats(vals):
  if not vals: return (0.0,0.0,0.0,0,0)
  muv=sum(vals)/len(vals)
  return tuple(r12(v) for v in (muv,med7(sorted(vals)),
   math.sqrt(sum((v-muv)**2 for v in vals)/len(vals)),min(vals),max(vals)))
 bands=[(0,1),(1,2),(2,4),(4,6),(6,8),(8,10),(10,None)]
 band_rows=[]
 for lo,hi in bands:
  c=sum(1 for b in dbits0 if b>=lo and (hi is None or b<hi))
  band_rows.append((lo,hi,c,r12(c/N) if N else 0.0))
 deciles=[r12(med7(sorted(dbits0),q/10)) if dbits0 else 0.0 for q in range(1,10)] if False else None
 sb=sorted(dbits0)
 def q7(q):
  if not sb: return 0.0
  h=(len(sb)-1)*q; lo=int(math.floor(h)); hi=min(lo+1,len(sb)-1)
  return sb[lo]+(h-lo)*(sb[hi]-sb[lo])
 deciles=[r12(q7(q/10)) for q in range(1,10)]
 root_tokens=sum(1 for r in recs0 if r[1]==0)
 tc_vals=[v for st in states0 for v in st[5].values()]
 out_deg=[len(st[3]) for st in states0]
 reach=set(); stack=[0]
 while stack:
  u=stack.pop()
  if u in reach: continue
  reach.add(u)
  stack.append(states0[u][4]); stack.extend(states0[u][3].values())
 Cs=[st[2] for st in states0]; bs=[st[0] for st in states0]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Bdmc0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,S,clones0,S/N if N else 0.0,
  root_tokens,root_tokens/N if N else 0.0,N-root_tokens,
  (N-root_tokens)/N if N else 0.0,
  sum(out_deg),max(out_deg) if out_deg else 0,
  sum(out_deg)/S if S else 0.0,len(reach),len(reach)/S if S else 0.0,
  cur0,states0[cur0][6],states0[cur0][2],
  sum(Cs),sum(bs),
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0,Brep0/N if N else 0.0,G0N))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0,Bppm0,Bctw0,Brep0)
 comp_rows=[tuple(r12(v) for v in (Bdmc0-Tx,Bdmc0/Tx if Tx else 0.0,Tx-Bdmc0)) for Tx in totals]
 dist=(stats(dbits0),deciles,band_rows,
  sorted(collections.Counter(visits).items()),stats(visits),
  tuple(r12(v) for v in (sum(1 for v in visits if v==0),sum(1 for v in visits if v==0)/S if S else 0.0,
   sum(1 for v in visits if v==1),sum(1 for v in visits if v==1)/S if S else 0.0,
   sum(1 for v in visits if v==2),sum(1 for v in visits if v==2)/S if S else 0.0,
   sum(1 for v in visits if 3<=v<=5),sum(1 for v in visits if 3<=v<=5)/S if S else 0.0,
   sum(1 for v in visits if 6<=v<=10),sum(1 for v in visits if 6<=v<=10)/S if S else 0.0,
   sum(1 for v in visits if v>10),sum(1 for v in visits if v>10)/S if S else 0.0)),
  sorted(collections.Counter(tc_vals).items()),
  stats(Cs),stats(bs))
 cw_top=(recs0[:10],recs0[-10:])
 cw_bot=()
 state_rows=[(i,st[6],r12(st[2]),r12(st[0]),len(st[3]),st[4])
  for i,st in enumerate(states0)]
 max_ids=sorted(state_rows,key=lambda r:(-r[1],r[0]))[:10]
 min_ids=sorted(state_rows,key=lambda r:(r[1],r[0]))[:10]
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  Bk,bk,stk,clk,_,_=dmc(x[:k])
  row=[k,Bk,Bk/k if k else 0.0,len(stk),clk]
  row+=[Bk/k-prev,(Bk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=Bk/k
 merges=pref
 def var_row(seq,**kw):
  B2,b2,st2,cl2,_,_=dmc(seq,**kw)
  n=len(seq)
  return tuple(r12(v) for v in (B2/n if n else 0.0,
   (B2/n-Hbits) if n else 0.0,len(st2),cl2,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,alpha0=0.1),var_row(x,alpha0=1.0),var_row(x,alpha0=2.0),
  var_row(x,T=2),var_row(x,T=3),var_row(x,T=6),var_row(x,T=8),
  var_row(x,T=float("inf")),
  var_row(x,beta=0.0),var_row(x,beta=0.25),var_row(x,beta=1.0),
  var_row(x,guard=False),var_row(x,reset_tc=False),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<=2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Bdmc0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Bdmc0/(2*N) if N else 0.0)),
  var_row(x,alpha0=1/V)]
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
  B2,b2,st2,cl2,_,_=dmc(seq2)
  n2=len(seq2)
  sens.append(tuple(r12(v) for v in (B2/n2 if n2 else 0.0,
   (B2/n2-base) if n2 else 0.0,(B2/n2)/base if n2 and base else 0.0,
   len(st2),cl2)))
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
 ent_comps=[(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
  ib=sum(dbits0[i] for i in range(N) if x[i] in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/Bdmc0) if Bdmc0 else 0.0,r12(_cum_cov[0]+(ib/Bdmc0 if Bdmc0 else 0.0)),r12(ib/(k*obs)) if obs else 0.0))
  _cum_cov[0]+=ib/Bdmc0 if Bdmc0 else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(dbits0[i] for i in range(N) if x[i] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/Bdmc0) if Bdmc0 else 0.0,r12(_cum_cov[0]+(ib_g/Bdmc0 if Bdmc0 else 0.0)),r12(ib_g/gttok) if gttok else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   B2,b2,st2,cl2,_,_=dmc(seq2)
   return Hb2,B2/N2 if N2 else 0.0,len(st2),len(st2)-len(states0),(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(r12(sum(dbits0[i] for i in range(N) if x[i]==v)),r12(sum(dbits0[i] for i in range(N) if x[i]==v)/Bdmc0) if Bdmc0 else 0.0,r12(sum(dbits0[i] for i in range(N) if x[i]==v)/f),sum(1 for r in recs0 if r[0]==v and r[1]==0),r12(sum(1 for r in recs0 if r[0]==v and r[1]==0)/f),sum(1 for r in recs0 if r[0]==v and r[1]!=0),r12(sum(1 for r in recs0 if r[0]==v and r[1]!=0)/f)),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-len(states0)),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-len(states0)),r12(At),r12(Rt)))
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 4105.6363548885, 8.716850010379, 2.03631089435, 1.304812360048, 0.766393721135, 21, 20, 0.044585987261, 30, 0.063694267516, 441, 0.936305732484, 20, 1, 0.952380952381, 21, 1.0, 20, 30, 51.90153837204, 1037.09846162796, 0.999999523163, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448), [(337.6363548885, 1.089606251297, -337.6363548885), (337.6363548885, 1.089606251297, -337.6363548885), (949.6363548885, 1.300898718279, -949.6363548885), (959.102431238801, 1.304812360048, -959.102431238801), (957.102431238801, 1.303983521997, -957.102431238801), (-143.3636451115, 0.966259438665, 143.3636451115), (1150.503317879802, 1.389323696589, -1150.503317879802), (859.710958817055, 1.264858508411, -859.710958817055), (913.118143141085, 1.286018146985, -913.118143141085), (641.6363548885, 1.185229894598, -641.6363548885)], ((8.716850010379, 6.009252313238, 6.420036060305, 1.808149710693, 26.641012386753), [3.481996597807, 4.228857394069, 4.878940575444, 5.291167889674, 6.009252313238, 7.312882955284, 8.581994580735, 12.34201909316, 20.63512912114], [(0, 1, 0, 0.0), (1, 2, 2, 0.004246284501), (2, 4, 75, 0.15923566879), (4, 6, 158, 0.335456475584), (6, 8, 87, 0.184713375796), (8, 10, 34, 0.072186836518), (10, None, 115, 0.244161358811)], [(10, 2), (11, 2), (12, 2), (13, 1), (14, 1), (16, 1), (20, 2), (21, 1), (24, 2), (25, 1), (30, 3), (35, 1), (45, 1), (58, 1)], (22.428571428571, 20.0, 12.187313577852, 10, 58), (0, 0.0, 0, 0.0, 0, 0.0, 0, 0.0, 2, 0.095238095238, 19, 0.904761904762), [(0, 20), (1, 198), (2, 62), (3, 23)], (49.385641029903, 43.80307674408, 18.032956743982, 29.396911621094, 103.5), (0.047619024913, 0.00048828125, 0.116642377974, 4.76837e-07, 0.5)), ([('insert', 0, 0.006802721088, 7.199672344836, False), ('path', 0, 0.006711409396, 7.219168520462, False), ('sys', 0, 0.006622516556, 7.238404739325, False), ('dirname', 0, 0.006535947712, 7.257387842693, False), ('path', 0, 0.01935483871, 5.691161904553, False), ('os', 0, 0.006369426752, 7.294620748892, False), ('__file__', 0, 0.006289308176, 7.312882955284, False), ('KP', 0, 0.006211180124, 7.330916878115, False), ('KD', 0, 0.006134969325, 7.348728154231, False), ('KI_PID', 0, 0.006060606061, 7.366322214246, False)], [('out_dir', 20, 0.005220583428, 7.581573239974, False), ('args', 20, 0.00691992614, 7.175027645309, False), ('dpi', 20, 1.0862e-08, 26.45619958961, False), ('print', 20, 1.062e-08, 26.488692968889, False), ('dumps', 20, 1.0388e-08, 26.520470600695, False), ('json', 20, 0.001332589058, 9.551552332002, False), ('out', 20, 0.002609529487, 8.581994580735, False), ('indent', 20, 0.001278088153, 9.611796939041, False), ('__name__', 20, 9.556e-09, 26.641012386753, False), ('main', 20, 0.00030697455, 11.66959332682, False)]), (), [(3, 58, 78.4375, 0.0625, 1, 3), (17, 45, 73.212306976318, 3.814697e-06, 1, 17), (16, 35, 56.424613952637, 7.629395e-06, 1, 16), (0, 30, 103.5, 0.5, 1, 0), (11, 30, 45.587646484375, 0.000244140625, 1, 11), (20, 30, 51.90153837204, 4.76837e-07, 0, 20), (15, 25, 42.849227905273, 1.5258789e-05, 1, 15), (4, 24, 63.21875, 0.03125, 1, 4), (7, 24, 43.40234375, 0.00390625, 1, 7), (14, 21, 35.698455810547, 3.0517578e-05, 1, 14)], [(1, 10, 61.75, 0.25, 1, 1), (2, 10, 40.875, 0.125, 1, 2), (8, 11, 32.701171875, 0.001953125, 1, 8), (18, 11, 47.606153488159, 1.907349e-06, 1, 18), (12, 12, 34.793823242188, 0.000122070312, 1, 12), (13, 12, 29.396911621094, 6.1035156e-05, 1, 13), (6, 13, 38.8046875, 0.0078125, 1, 6), (9, 14, 30.3505859375, 0.0009765625, 1, 9), (10, 16, 31.17529296875, 0.00048828125, 1, 10), (5, 20, 51.609375, 0.015625, 1, 5)], [(1, 0.0, 0.0, 1, 0, 0.0, 0.0), (2, 3.0, 1.5, 1, 0, 1.5, 0.0), (4, 10.906890595609, 2.726722648902, 1, 0, 1.226722648902, 1.817815099268), (8, 28.186787132638, 3.52334839158, 1, 0, 0.796625742678, 1.292155031975), (16, 75.728321402314, 4.733020087645, 1, 0, 1.209671696065, 1.343330139862), (32, 172.522438848702, 5.391326214022, 2, 1, 0.658306126377, 1.13908796375), (64, 358.195143738392, 5.596799120912, 4, 3, 0.20547290689, 1.038111755574), (128, 840.517752179812, 6.566544938905, 5, 4, 0.969745817992, 1.173267933517), (256, 1717.58715543029, 6.7093248259, 12, 11, 0.142779886995, 1.021743533064), (471, 4105.6363548885, 8.716850010379, 21, 20, 2.007525184479, 1.299214188696)], [(9.279504920465, 2.598965804436, 21, 20, 0.562654910086, 1.064547962787), (8.507741491302, 1.827202375273, 21, 20, -0.209108519077, 0.976010999521), (8.319714306181, 1.639175190152, 21, 20, -0.397135704198, 0.954440456848), (16.104432448343, 9.423893332314, 68, 67, 7.387582437964, 1.847505971672), (10.254695400774, 3.574156284745, 33, 32, 1.537845390395, 1.176422146597), (7.614822048658, 0.934282932629, 11, 10, -1.102027961721, 0.873574977152), (7.245747845445, 0.565208729416, 7, 6, -1.471102164933, 0.831234658944), (7.191654449807, 0.511115333778, 1, 0, -1.525195560572, 0.825029046186), (1.915436099936, -4.765103016093, 21, 20, -6.801413910443, 0.21973948131), (11.822132629972, 5.141593513943, 21, 20, 3.105282619593, 1.356239079013), (7.191654449807, 0.511115333778, 21, 20, -1.525195560572, 0.825029046186), (8.716850010379, 2.03631089435, 21, 20, 0.0, 1.0), (8.716850010379, 2.03631089435, 21, 20, 0.0, 1.0), (8.220052226943, 1.539513110914, 21, 20, -0.496797783436, 0.943007189197), (7.136717213941, 0.456178097912, 26, 25, -1.580132796438, 0.818726627789), (7.272505349435, 0.591966233405, 21, 20, -1.444344660944, 0.834304288909), (6.412982126277, -0.267556989752, 37, 36, -2.303867884102, 0.735699492207), (8.340243513054, 1.659704397025, 38, 37, -0.376606497325, 0.956795574448), (8.294918223849, 1.61437910782, 23, 22, -0.42193178653, 0.951595841843), (8.518934353791, 1.838395237762, 20, 19, -0.197915656588, 0.977295048515)], 0.589523980963135, [], [(8.756070455438, 0.039220445059, 1.004499382806, 21, 20), (8.688796927311, -0.028053083068, 0.996781740762, 21, 20)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.67402563981, 1.100893899145, -1.36228525454, 0.843718171941, 10.765726566626), (-5.761218521549, 0.137611737393, -7.797529415899, 0.105464771493, -92.019798106057), (0.097631184921, 1.014614267385, -1.938679709429, 0.777594003898, 1.559392668698), (0.211022234441, 1.031587605547, -1.825288659909, 0.790602263692, 3.370506315031), (-4.72300196104, 0.293020835743, -6.75931285539, 0.224569328675, -75.437112007429), (-0.406371309217, 0.939170880949, -2.442682203566, 0.719774666232, -6.490676527949), (-5.850030641453, 0.124317582781, -7.886341535803, 0.09527621487, -93.438330194769), (2.340692306476, 1.350374762549, 0.304381412126, 1.034918739196, 37.386194025569), (-1.401805974009, 0.790165741168, -3.438116868359, 0.605578062687, -22.390038188911), (0.020097826646, 1.003008413887, -2.016213067704, 0.768699350648, 0.321008124136), (-6.660441289383, 0.003008413887, -8.696752183733, 0.002305629513, -106.382436363733), (0.359800586731, 1.053858016618, -1.676510307619, 0.807670166904, 5.746835886469), (1.319460883971, 1.197508144336, -0.716850010379, 0.917762722827, 21.074799315058), (0.0, 1.0, -2.03631089435, 0.766393721135, 0.0), (0.004246284501, 1.000635620034, -2.032064609849, 0.766880856338, 0.067822847029), (0.511115333778, 1.076508096862, -1.525195560572, 0.825029046186, 8.163677466366), (-0.68696923549, 0.897168593199, -2.72328012984, 0.687584376627, -10.972465307198), (0.293366919456, 1.043913659416, -1.742943974894, 0.800048873983, 4.685738719751), (-0.194147930854, 0.97093828395, -2.230458825203, 0.744121004428, -3.100985205304), (0.184701840492, 1.027647744783, -1.851609053858, 0.78758277914, 2.950109600651), (0.094970887194, 1.014216051361, -1.941340007156, 0.777288813637, 1.516901647258), (0.0, 1.0, -2.03631089435, 0.766393721135, 0.0), (0.167156380737, 1.025021390914, -1.869154513613, 0.785569958025, 2.669868596382), (-0.528159700629, 0.920940557123, -2.564470594979, 0.705803060518, -8.435914874227), (0.369726898004, 1.055343871442, -1.666583996346, 0.808808916712, 5.905381714205), (-0.201175666464, 0.969886312621, -2.237486560813, 0.743314780207, -3.213234169575), (0.047923549253, 1.007173605067, -1.988387345097, 0.771891527016, 0.765448370049), (-0.054750609422, 0.991804462414, -2.091061503772, 0.760112712587, -0.874492089886), (-0.187221477956, 0.971975094419, -2.223532372306, 0.744915609462, -2.990353956927), (0.234595678216, 1.035116279411, -1.801715216134, 0.793306617185, 3.747027970772), (0.223602416104, 1.033470714297, -1.812708478246, 0.792045466414, 3.57144050498), (0.202547144894, 1.030318981953, -1.833763749456, 0.789629998535, 3.235139807732), (0.309166334236, 1.0462786504, -1.727144560114, 0.801861388224, 4.938091403963), (0.258236513792, 1.038655041054, -1.778074380558, 0.796018701889, 4.124626027272), (0.325021341142, 1.048651962888, -1.711289553208, 0.803680280013, 5.191332021197), (-6.61793064872, 0.009371768688, -8.654241543069, 0.007182464679, -105.703444487869), (0.32299278514, 1.048348311346, -1.71331810921, 0.803447563378, 5.158931355778), (-6.660801648883, 0.002954472207, -8.697112543233, 0.002264288949, -106.388192126743), (-5.257581542286, 0.21300041045, -7.293892436636, 0.163242177168, -83.975567015498), (-0.488853417947, 0.926824256328, -2.525164312296, 0.710312290645, -7.808103902784), (-6.625404273702, 0.00825305284, -8.661715168052, 0.006325087877, -105.822815322258)], [(86.674731810364, 1.844986645807, -231.508909470195, 0.449782513788), (84.606549992182, 1.824824068076, -233.577091288377, 0.444867153063), (105.071742243639, 2.024337972477, -213.11189903692, 0.493505914574), (161.065836104842, 2.570220960155, -157.117805175717, 0.626584721941), (116.089876458517, 2.131753087342, -202.093764822042, 0.519692250661), (74.424731810364, 1.725562146938, -243.758909470195, 0.42066845411), (74.424731810364, 1.725562146938, -243.758909470195, 0.42066845411), (96.314328413336, 1.938962482021, -221.869312867223, 0.472692537523), (116.297198720966, 2.133774259366, -201.886442559593, 0.520184984761), (69.24632439307, 1.675078170549, -248.937316887489, 0.408361151043), (62.66816856454, 1.610948132728, -255.515472716018, 0.392727124809), (-78.854168893791, 0.231255542535, -397.03781017435, 0.056376938817), (-95.80186572915, 0.066033485264, -413.985507009709, 0.01609806069), (-102.263166278808, 0.003042662392, -420.446807559367, 0.000741759482)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.237401624261, 0.237401624261, 18.743937293787), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.168010337947, 0.405411962208, 10.777958616725), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.161545431576, 0.566957393784, 9.612272418051), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.098926684723, 0.665884078507, 8.461604026396), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.037541309676, 0.703425388183, 7.706548290856), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.080696936179, 0.784122324362, 6.9023390605), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.029480155027, 0.813602479389, 5.763561724984), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.046514363829, 0.860116843218, 5.967845723809), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.055704870171, 0.915821713389, 6.352887225468), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.915821713389, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.084178286611, 1.0, 4.266733750668)], [('DT', 6, 0.012738853503, 6.294620748892, (35.921309836918, 0.008749267283, 5.98688497282, 1, 0.166666666667, 5, 0.833333333333), 0.055580874201, 0.012002961166, 8.721937944154, 0.005087933775, 1.000583689494, 6.68109215425, 0.000553038221, 21, 0, 0, 0.005087933775, 8.73715297087, 0.020302960491, 1.002329162538, 6.667022364246, -0.013516751783, 21, 0, 0, 0.020302960491), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (22.086580765307, 0.005379575505, 7.362193588436, 1, 0.333333333333, 2, 0.666666666667), 0.032205387295, 0.006954910634, 8.721559659422, 0.004709649043, 1.000540292541, 6.678655458446, -0.001883657583, 21, 0, 0, 0.004709649043, 8.719451501342, 0.002601490963, 1.000298443929, 6.667384165276, -0.013154950753, 21, 0, 0, 0.002601490963), ('KD', 3, 0.006369426752, 7.294620748892, (32.809723291045, 0.007991385611, 10.936574430348, 1, 0.333333333333, 2, 0.666666666667), 0.032205387295, 0.006954910634, 8.721559659422, 0.004709649043, 1.000540292541, 6.678655458446, -0.001883657583, 21, 0, 0, 0.004709649043, 8.69211914002, -0.024730870359, 0.997162866135, 6.667384165276, -0.013154950753, 21, 0, 0, -0.024730870359), ('KI_PID', 3, 0.006369426752, 7.294620748892, (32.714944147081, 0.007968300482, 10.90498138236, 1, 0.333333333333, 2, 0.666666666667), 0.032205387295, 0.006954910634, 8.721218338899, 0.00436832852, 1.000501136135, 6.678655458446, -0.001883657583, 21, 0, 0, 0.00436832852, 8.692478022396, -0.024371987983, 0.997204037244, 6.667384165276, -0.013154950753, 21, 0, 0, -0.024371987983), ('KP', 3, 0.006369426752, 7.294620748892, (32.709303943069, 0.007966926711, 10.903101314356, 1, 0.333333333333, 2, 0.666666666667), 0.032205387295, 0.006954910634, 8.721559659422, 0.004709649043, 1.000540292541, 6.678655458446, -0.001883657583, 21, 0, 0, 0.004709649043, 8.69211914002, -0.024730870359, 0.997162866135, 6.667384165276, -0.013154950753, 21, 0, 0, -0.024730870359), ('Q_START', 4, 0.008492569002, 6.879583249613, (40.267643772027, 0.009807893416, 10.066910943007, 1, 0.25, 3, 0.75), 0.040497356543, 0.00874560188, 8.721740274098, 0.004890263719, 1.000561012718, 6.679698490352, -0.000840625677, 21, 0, 0, 0.004890263719, 8.693310445557, -0.023539564822, 0.997299533112, 6.66652973132, -0.014009384709, 21, 0, 0, -0.023539564822), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (44.762860126241, 0.010902782482, 8.952572025248, 1, 0.2, 4, 0.8), 0.04825286817, 0.010420442483, 8.7216526937, 0.004802683321, 1.000550965465, 6.680474081792, -6.5034237e-05, 21, 0, 0, 0.004802683321, 8.699016963285, -0.017833047094, 0.997954186768, 6.666460508509, -0.01407860752, 21, 0, 0, -0.017833047094), ('T_END', 3, 0.006369426752, 7.294620748892, (23.122977662039, 0.005632008211, 7.70765922068, 1, 0.333333333333, 2, 0.666666666667), 0.032205387295, 0.006954910634, 8.721559659422, 0.004709649043, 1.000540292541, 6.678655458446, -0.001883657583, 21, 0, 0, 0.004709649043, 8.714637474158, -0.002212536221, 0.999746177092, 6.667384165276, -0.013154950753, 21, 0, 0, -0.002212536221), ('_', 15, 0.031847133758, 4.972692654004, (58.612312755732, 0.014276060442, 3.907487517049, 0, 0.0, 15, 1.0), 0.109770952004, 0.023705573059, 8.722182021488, 0.005332011109, 1.000611690129, 6.684071421262, 0.003532305233, 21, 0, 0, 0.005332011109, 8.649474948801, -0.067375061578, 0.992270710004, 6.690025040516, 0.009485924487, 20, -1, -1, -0.067375061578), ('abs', 3, 0.006369426752, 7.294620748892, (26.616940972866, 0.006483024475, 8.872313657622, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.722375082819, 0.00552507244, 1.000633838191, 6.678655458446, -0.001883657583, 21, 0, 0, 0.00552507244, 8.706125562525, -0.010724447854, 0.998769687692, 6.667384165276, -0.013154950753, 21, 0, 0, -0.010724447854), ('ap', 4, 0.008492569002, 6.879583249613, (31.594980757415, 0.007695513686, 7.898745189354, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.646042189361, -0.070807821018, 0.991876902673, 6.679698490352, -0.000840625677, 20, -1, -1, -0.070807821018, 8.626231348623, -0.090618661756, 0.989604196281, 6.66652973132, -0.014009384709, 20, -1, -1, -0.090618661756), ('args', 6, 0.012738853503, 6.294620748892, (46.800428571482, 0.011399068141, 7.80007142858, 0, 0.0, 6, 1.0), 0.055580874201, 0.012002961166, 8.72402294986, 0.007172939481, 1.000822882059, 6.68109215425, 0.000553038221, 21, 0, 0, 0.007172939481, 8.708266666778, -0.008583343601, 0.999015315901, 6.667022364246, -0.013516751783, 21, 0, 0, -0.008583343601), ('ax', 3, 0.006369426752, 7.294620748892, (34.320052713168, 0.008359252926, 11.440017571056, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.72546110187, 0.008611091491, 1.000987867347, 6.678655458446, -0.001883657583, 21, 0, 0, 0.008611091491, 8.6926935106, -0.024156499779, 0.997228758124, 6.667384165276, -0.013154950753, 21, 0, 0, -0.024156499779), ('axes', 9, 0.019108280255, 5.70965824817, (57.352347252418, 0.013969173666, 6.372483028046, 0, 0.0, 9, 1.0), 0.075623570382, 0.016331279268, 8.725190001751, 0.008339991372, 1.000956766649, 6.682430857406, 0.001891741376, 21, 0, 0, 0.008339991372, 8.744004470244, 0.027154459866, 1.003115168878, 6.671618171492, -0.008920944537, 21, 0, 0, 0.027154459866), ('bench', 4, 0.008492569002, 6.879583249613, (36.170772113374, 0.008810028212, 9.042693028344, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.724377350561, 0.007527340182, 1.000863539028, 6.679698490352, -0.000840625677, 21, 0, 0, 0.007527340182, 8.699013002526, -0.017837007853, 0.997953732388, 6.66652973132, -0.014009384709, 21, 0, 0, -0.017837007853), ('c', 3, 0.006369426752, 7.294620748892, (35.188171612578, 0.008570698564, 11.729390537526, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.723162788513, 0.006312778134, 1.000724204056, 6.678655458446, -0.001883657583, 21, 0, 0, 0.006312778134, 8.689260528519, -0.02758948186, 0.996834925251, 6.667384165276, -0.013154950753, 21, 0, 0, -0.02758948186), ('col', 9, 0.019108280255, 5.70965824817, (57.35894719783, 0.013970781199, 6.373216355314, 0, 0.0, 9, 1.0), 0.075623570382, 0.016331279268, 8.725149015026, 0.008299004647, 1.000952064638, 6.682430857406, 0.001891741376, 21, 0, 0, 0.008299004647, 8.744004470244, 0.027154459866, 1.003115168878, 6.671618171492, -0.008920944537, 21, 0, 0, 0.027154459866), ('ctl', 5, 0.010615711253, 6.557655154725, (33.198512746024, 0.008086082126, 6.639702549205, 0, 0.0, 5, 1.0), 0.04825286817, 0.010420442483, 8.724558014781, 0.007708004402, 1.000884264888, 6.680474081792, -6.5034237e-05, 21, 0, 0, 0.007708004402, 8.724794462175, 0.007944451796, 1.000911390214, 6.666460508509, -0.01407860752, 21, 0, 0, 0.007944451796), ('default', 3, 0.006369426752, 7.294620748892, (30.26410602504, 0.007371355719, 10.08803534168, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.721698508333, 0.004848497954, 1.000556221336, 6.678655458446, -0.001883657583, 21, 0, 0, 0.004848497954, 8.6986209016, -0.018229108779, 0.997908750436, 6.667384165276, -0.013154950753, 21, 0, 0, -0.018229108779), ('e', 7, 0.014861995754, 6.072228327555, (37.770857447516, 0.009199757159, 5.395836778217, 0, 0.0, 7, 1.0), 0.062553366486, 0.013508704919, 8.724377086209, 0.00752707583, 1.000863508701, 6.681606143442, 0.001067027413, 21, 0, 0, 0.00752707583, 8.74900006724, 0.032150056861, 1.003688265465, 6.668113963956, -0.012425152073, 21, 0, 0, 0.032150056861), ('err', 3, 0.006369426752, 7.294620748892, (21.148444656374, 0.005151075943, 7.049481552125, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.72271648139, 0.005866471011, 1.000673003551, 6.678655458446, -0.001883657583, 21, 0, 0, 0.005866471011, 8.719101723685, 0.002251713306, 1.000258317317, 6.667384165276, -0.013154950753, 21, 0, 0, 0.002251713306), ('f', 6, 0.012738853503, 6.294620748892, (45.803593818404, 0.011156271491, 7.633932303067, 0, 0.0, 6, 1.0), 0.055580874201, 0.012002961166, 8.723883982591, 0.007033972213, 1.000806939686, 6.68109215425, 0.000553038221, 21, 0, 0, 0.007033972213, 8.711024450631, -0.005825559748, 0.999331689803, 6.667022364246, -0.013516751783, 21, 0, 0, -0.005825559748), ('fig', 4, 0.008492569002, 6.879583249613, (40.91446146034, 0.009965437249, 10.228615365085, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.721582768296, 0.004732757917, 1.000542943599, 6.679698490352, -0.000840625677, 21, 0, 0, 0.004732757917, 8.69742819552, -0.019421814859, 0.997771922789, 6.66652973132, -0.014009384709, 21, 0, 0, -0.019421814859), ('float', 7, 0.014861995754, 6.072228327555, (41.072780935561, 0.010003998743, 5.867540133652, 0, 0.0, 7, 1.0), 0.062553366486, 0.013508704919, 8.724629543492, 0.007779533113, 1.000892470686, 6.681606143442, 0.001067027413, 21, 0, 0, 0.007779533113, 8.732858377535, 0.016008367156, 1.001836485329, 6.668113963956, -0.012425152073, 21, 0, 0, 0.016008367156), ('gazebo', 3, 0.006369426752, 7.294620748892, (30.637294466922, 0.007462252333, 10.212431488974, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.723099579728, 0.006249569349, 1.000716952723, 6.678655458446, -0.001883657583, 21, 0, 0, 0.006249569349, 8.694049287547, -0.022800722832, 0.997384293316, 6.667384165276, -0.013154950753, 21, 0, 0, -0.022800722832), ('inertia', 4, 0.008492569002, 6.879583249613, (23.630235959766, 0.005755559898, 5.907558989941, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.722598918846, 0.005748908467, 1.000659516736, 6.679698490352, -0.000840625677, 21, 0, 0, 0.005748908467, 8.724920459471, 0.008070449092, 1.000925844667, 6.66652973132, -0.014009384709, 21, 0, 0, 0.008070449092), ('join', 3, 0.006369426752, 7.294620748892, (36.454755783414, 0.008879197433, 12.151585261138, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.723099579728, 0.006249569349, 1.000716952723, 6.678655458446, -0.001883657583, 21, 0, 0, 0.006249569349, 8.687809068942, -0.029040941437, 0.996668413314, 6.667384165276, -0.013154950753, 21, 0, 0, -0.029040941437), ('k', 4, 0.008492569002, 6.879583249613, (38.96757636812, 0.009491239116, 9.74189409203, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.722716668724, 0.005866658345, 1.000673025042, 6.679698490352, -0.000840625677, 21, 0, 0, 0.005866658345, 8.69541282494, -0.021437185439, 0.99754071879, 6.66652973132, -0.014009384709, 21, 0, 0, -0.021437185439), ('key', 3, 0.006369426752, 7.294620748892, (30.01127012728, 0.007309773086, 10.003756709093, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.723494295955, 0.006644285576, 1.000762234703, 6.678655458446, -0.001883657583, 21, 0, 0, 0.006644285576, 8.697405099771, -0.019444910608, 0.997769273237, 6.667384165276, -0.013154950753, 21, 0, 0, -0.019444910608), ('ki', 8, 0.016985138004, 5.879583249613, (50.690684993042, 0.012346608567, 6.33633562413, 0, 0.0, 8, 1.0), 0.069221512566, 0.014948723624, 8.724222117349, 0.00737210697, 1.000845730621, 6.682046156411, 0.001507040382, 21, 0, 0, 0.00737210697, 8.65981197527, -0.057038035109, 0.993456577199, 6.669663659895, -0.010875456134, 20, -1, -1, -0.057038035109), ('label', 4, 0.008492569002, 6.879583249613, (37.8756842023, 0.00922528956, 9.468921050575, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.723659226619, 0.00680921624, 1.000781155605, 6.679698490352, -0.000840625677, 21, 0, 0, 0.00680921624, 8.695519105761, -0.021330904618, 0.997552911362, 6.66652973132, -0.014009384709, 21, 0, 0, -0.021330904618), ('len', 8, 0.016985138004, 5.879583249613, (45.845313025451, 0.011166432938, 5.730664128181, 0, 0.0, 8, 1.0), 0.069221512566, 0.014948723624, 8.725165380379, 0.00831537, 1.000953942077, 6.682046156411, 0.001507040382, 21, 0, 0, 0.00831537, 8.743431886274, 0.026581875895, 1.00304948185, 6.669663659895, -0.010875456134, 21, 0, 0, 0.026581875895), ('math', 6, 0.012738853503, 6.294620748892, (41.03744177318, 0.009995391268, 6.839573628863, 0, 0.0, 6, 1.0), 0.055580874201, 0.012002961166, 8.722777098388, 0.005927088009, 1.000679957554, 6.68109215425, 0.000553038221, 21, 0, 0, 0.005927088009, 8.725481796931, 0.008631786552, 1.000990241491, 6.667022364246, -0.013516751783, 21, 0, 0, 0.008631786552), ('max', 8, 0.016985138004, 5.879583249613, (50.109718015738, 0.012205103834, 6.263714751967, 0, 0.0, 8, 1.0), 0.069221512566, 0.014948723624, 8.721849779869, 0.00499976949, 1.000573575258, 6.682046156411, 0.001507040382, 21, 0, 0, 0.00499976949, 8.737317365807, 0.020467355428, 1.002348021981, 6.669663659895, -0.010875456134, 21, 0, 0, 0.020467355428), ('name', 6, 0.012738853503, 6.294620748892, (47.3122452822, 0.01152373011, 7.8853742137, 0, 0.0, 6, 1.0), 0.055580874201, 0.012002961166, 8.724552803634, 0.007702793255, 1.000883667064, 6.68109215425, 0.000553038221, 21, 0, 0, 0.007702793255, 8.710174329514, -0.006675680865, 0.999234163619, 6.667022364246, -0.013516751783, 21, 0, 0, -0.006675680865), ('open', 3, 0.006369426752, 7.294620748892, (32.818965786246, 0.007993636784, 10.939655262082, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.722622406428, 0.005772396049, 1.000662211239, 6.678655458446, -0.001883657583, 21, 0, 0, 0.005772396049, 8.693498287291, -0.023351723088, 0.99732108238, 6.667384165276, -0.013154950753, 21, 0, 0, -0.023351723088), ('os', 5, 0.010615711253, 6.557655154725, (45.199300135051, 0.011009085128, 9.03986002701, 1, 0.2, 4, 0.8), 0.04825286817, 0.010420442483, 8.721218383506, 0.004368373127, 1.000501141252, 6.680474081792, -6.5034237e-05, 21, 0, 0, 0.004368373127, 8.697575629968, -0.019274380411, 0.997788836519, 6.666460508509, -0.01407860752, 21, 0, 0, -0.019274380411), ('out', 3, 0.006369426752, 7.294620748892, (36.300878794956, 0.008841717984, 12.100292931652, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.723099579728, 0.006249569349, 1.000716952723, 6.678655458446, -0.001883657583, 21, 0, 0, 0.006249569349, 8.687809068942, -0.029040941437, 0.996668413314, 6.667384165276, -0.013154950753, 21, 0, 0, -0.029040941437), ('out_dir', 4, 0.008492569002, 6.879583249613, (39.681499112778, 0.009665127567, 9.920374778194, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.723084427307, 0.006234416928, 1.000715214432, 6.679698490352, -0.000840625677, 21, 0, 0, 0.006234416928, 8.69320839406, -0.023641616319, 0.997287825729, 6.66652973132, -0.014009384709, 21, 0, 0, -0.023641616319), ('p', 12, 0.025477707006, 5.294620748892, (51.769740765179, 0.012609431594, 4.314145063765, 4, 0.333333333333, 8, 0.666666666667), 0.093501947624, 0.020192202127, 8.526168752881, -0.190681257498, 0.978124981241, 6.683359532279, 0.00282041625, 20, -1, -1, -0.190681257498, 8.378543058806, -0.338306951573, 0.961189311372, 6.679539369755, -0.000999746274, 19, -2, -2, -0.338306951573), ('path', 9, 0.019108280255, 5.70965824817, (61.677610550963, 0.015022667674, 6.853067838996, 2, 0.222222222222, 7, 0.777777777778), 0.075623570382, 0.016331279268, 8.722795317371, 0.005945306992, 1.000682047642, 6.682430857406, 0.001891741376, 21, 0, 0, 0.005945306992, 8.71704513185, 0.000195121471, 1.000022384402, 6.671618171492, -0.008920944537, 21, 0, 0, 0.000195121471), ('payload', 6, 0.012738853503, 6.294620748892, (47.245587290287, 0.011507494382, 7.874264548381, 0, 0.0, 6, 1.0), 0.055580874201, 0.012002961166, 8.725504623726, 0.008654613347, 1.000992860189, 6.68109215425, 0.000553038221, 21, 0, 0, 0.008654613347, 8.711259756479, -0.0055902539, 0.99935868417, 6.667022364246, -0.013516751783, 21, 0, 0, -0.0055902539), ('payload_kg', 5, 0.010615711253, 6.557655154725, (30.970292809805, 0.007543359941, 6.194058561961, 2, 0.4, 3, 0.6), 0.04825286817, 0.010420442483, 8.723264044911, 0.006414034532, 1.000735820225, 6.680474081792, -6.5034237e-05, 21, 0, 0, 0.006414034532, 8.727281611774, 0.010431601395, 1.001196716862, 6.666460508509, -0.01407860752, 21, 0, 0, 0.010431601395), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (19.419447592259, 0.004729948274, 6.47314919742, 1, 0.333333333333, 2, 0.666666666667), 0.032205387295, 0.006954910634, 8.721559659422, 0.004709649043, 1.000540292541, 6.678655458446, -0.001883657583, 21, 0, 0, 0.004709649043, 8.719451501342, 0.002601490963, 1.000298443929, 6.667384165276, -0.013154950753, 21, 0, 0, 0.002601490963), ('q', 6, 0.012738853503, 6.294620748892, (33.387981163895, 0.008132230494, 5.564663527316, 0, 0.0, 6, 1.0), 0.055580874201, 0.012002961166, 8.725074064443, 0.008224054064, 1.000943466281, 6.68109215425, 0.000553038221, 21, 0, 0, 0.008224054064, 8.741957100034, 0.025107089655, 1.00288029387, 6.667022364246, -0.013516751783, 21, 0, 0, 0.025107089655), ('qd', 6, 0.012738853503, 6.294620748892, (33.803687167647, 0.008233483009, 5.633947861275, 0, 0.0, 6, 1.0), 0.055580874201, 0.012002961166, 8.724543649691, 0.007693639312, 1.00088261692, 6.68109215425, 0.000553038221, 21, 0, 0, 0.007693639312, 8.571027226561, -0.145822783818, 0.983271160609, 6.667022364246, -0.013516751783, 20, -1, -1, -0.145822783818), ('qdes', 3, 0.006369426752, 7.294620748892, (22.444655969489, 0.005466791023, 7.48155198983, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.72271648139, 0.005866471011, 1.000673003551, 6.678655458446, -0.001883657583, 21, 0, 0, 0.005866471011, 8.713721038958, -0.003128971421, 0.999641043334, 6.667384165276, -0.013154950753, 21, 0, 0, -0.003128971421), ('qq', 4, 0.008492569002, 6.879583249613, (26.105428530026, 0.006358436616, 6.526357132507, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.724675555194, 0.007825544815, 1.000897749165, 6.679698490352, -0.000840625677, 21, 0, 0, 0.007825544815, 8.725533138884, 0.008683128505, 1.000996131457, 6.66652973132, -0.014009384709, 21, 0, 0, 0.008683128505), ('r', 18, 0.03821656051, 4.70965824817, (84.116986323032, 0.020488172612, 4.673165906835, 0, 0.0, 18, 1.0), 0.124757439597, 0.026941978229, 8.727165386684, 0.010315376305, 1.001183383481, 6.684648850409, 0.00410973438, 21, 0, 0, 0.010315376305, 8.804553165768, 0.087703155389, 1.010061335836, 6.70263625353, 0.022097137501, 20, -1, -1, 0.087703155389), ('rows', 18, 0.03821656051, 4.70965824817, (88.417599646864, 0.021535662685, 4.91208886927, 0, 0.0, 18, 1.0), 0.124757439597, 0.026941978229, 8.722880696037, 0.006030685658, 1.000691842311, 6.684648850409, 0.00410973438, 21, 0, 0, 0.006030685658, 8.654558731948, -0.062291278431, 0.992853923337, 6.70263625353, 0.022097137501, 20, -1, -1, -0.062291278431), ('run_step', 3, 0.006369426752, 7.294620748892, (30.880353015862, 0.007521453521, 10.293451005287, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.720681206697, 0.003831196318, 1.000439516146, 6.678655458446, -0.001883657583, 21, 0, 0, 0.003831196318, 8.694489347059, -0.02236066332, 0.997434777093, 6.667384165276, -0.013154950753, 21, 0, 0, -0.02236066332), ('series', 3, 0.006369426752, 7.294620748892, (32.616016757672, 0.007944204975, 10.872005585891, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.723494295955, 0.006644285576, 1.000762234703, 6.678655458446, -0.001883657583, 21, 0, 0, 0.006644285576, 8.692722524933, -0.024127485446, 0.997232086658, 6.667384165276, -0.013154950753, 21, 0, 0, -0.024127485446), ('sqrt', 3, 0.006369426752, 7.294620748892, (26.060810000115, 0.006347568987, 8.686936666705, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.723409161975, 0.006559151596, 1.000752468104, 6.678655458446, -0.001883657583, 21, 0, 0, 0.006559151596, 8.707624554646, -0.009225455733, 0.998941652578, 6.667384165276, -0.013154950753, 21, 0, 0, -0.009225455733), ('ss', 3, 0.006369426752, 7.294620748892, (22.525292875707, 0.005486431561, 7.508430958569, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.722375082819, 0.00552507244, 1.000633838191, 6.678655458446, -0.001883657583, 21, 0, 0, 0.00552507244, 8.714911459158, -0.001938551221, 0.999777608744, 6.667384165276, -0.013154950753, 21, 0, 0, -0.001938551221), ('stats', 4, 0.008492569002, 6.879583249613, (31.507130218083, 0.007674116141, 7.876782554521, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.722912176567, 0.006062166188, 1.000695453768, 6.679698490352, -0.000840625677, 21, 0, 0, 0.006062166188, 8.708151302217, -0.008698708162, 0.999002081239, 6.66652973132, -0.014009384709, 21, 0, 0, -0.008698708162), ('sum', 7, 0.014861995754, 6.072228327555, (42.191157841588, 0.010276399124, 6.027308263084, 0, 0.0, 7, 1.0), 0.062553366486, 0.013508704919, 8.725459650871, 0.008609640492, 1.000987700888, 6.681606143442, 0.001067027413, 21, 0, 0, 0.008609640492, 8.736164149957, 0.019314139578, 1.002215724666, 6.668113963956, -0.012425152073, 21, 0, 0, 0.019314139578), ('t', 9, 0.019108280255, 5.70965824817, (52.315035115653, 0.012742247631, 5.812781679517, 0, 0.0, 9, 1.0), 0.075623570382, 0.016331279268, 8.723017072725, 0.006167062347, 1.000707487491, 6.682430857406, 0.001891741376, 21, 0, 0, 0.006167062347, 8.750407078607, 0.033557068228, 1.003849678288, 6.671618171492, -0.008920944537, 21, 0, 0, 0.033557068228), ('tau', 8, 0.016985138004, 5.879583249613, (44.325347127666, 0.01079621849, 5.540668390958, 0, 0.0, 8, 1.0), 0.069221512566, 0.014948723624, 8.722839732384, 0.005989722005, 1.000687142947, 6.682046156411, 0.001507040382, 21, 0, 0, 0.005989722005, 8.74962378468, 0.032773774301, 1.003759818542, 6.669663659895, -0.010875456134, 21, 0, 0, 0.032773774301), ('taus', 4, 0.008492569002, 6.879583249613, (29.595122220643, 0.007208412938, 7.398780555161, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.720080857821, 0.003230847442, 1.000370643918, 6.679698490352, -0.000840625677, 21, 0, 0, 0.003230847442, 8.710846836434, -0.006003173945, 0.999311313842, 6.66652973132, -0.014009384709, 21, 0, 0, -0.006003173945), ('tip', 3, 0.006369426752, 7.294620748892, (19.319830544527, 0.004705684789, 6.439943514842, 1, 0.333333333333, 2, 0.666666666667), 0.032205387295, 0.006954910634, 8.722251068262, 0.005401057884, 1.000619611199, 6.678655458446, -0.001883657583, 21, 0, 0, 0.005401057884, 8.723943775443, 0.007093765064, 1.000813799142, 6.667384165276, -0.013154950753, 21, 0, 0, 0.007093765064), ('track', 4, 0.008492569002, 6.879583249613, (29.846458552117, 0.007269630326, 7.461614638029, 0, 0.0, 4, 1.0), 0.040497356543, 0.00874560188, 8.724293798961, 0.007443788582, 1.00085395396, 6.679698490352, -0.000840625677, 21, 0, 0, 0.007443788582, 8.71535801391, -0.001491996469, 0.999828837657, 6.66652973132, -0.014009384709, 21, 0, 0, -0.001491996469), ('w', 3, 0.006369426752, 7.294620748892, (32.775979342521, 0.007983166679, 10.925326447507, 0, 0.0, 3, 1.0), 0.032205387295, 0.006954910634, 8.723162788513, 0.006312778134, 1.000724204056, 6.678655458446, -0.001883657583, 21, 0, 0, 0.006312778134, 8.69209305394, -0.024756956439, 0.997159873531, 6.667384165276, -0.013154950753, 21, 0, 0, -0.024756956439), ('x', 18, 0.03821656051, 4.70965824817, (62.688794313312, 0.015268959278, 3.482710795184, 0, 0.0, 18, 1.0), 0.124757439597, 0.026941978229, 8.729013857085, 0.012163846706, 1.001395440634, 6.684648850409, 0.00410973438, 21, 0, 0, 0.012163846706, 8.71895594007, 0.002105929691, 1.000241592971, 6.70263625353, 0.022097137501, 20, -1, -1, 0.002105929691)], (63, (-0.014376419763, -0.008583343601, -0.338306951573, 0.087703155389), (0.002051513485, 0.006167062347, -0.190681257498, 0.012163846706)), ((2, 27, 11, 10, 13, 0), (['p', 'qd'], ['KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', '_', 'abs', 'ap', 'ax', 'bench', 'c', 'default', 'fig', 'gazebo', 'join', 'k', 'key', 'ki', 'label', 'open', 'os', 'out', 'out_dir', 'rows', 'run_step', 'series', 'w'], ['T_END', 'args', 'f', 'name', 'payload', 'qdes', 'sqrt', 'ss', 'stats', 'taus', 'track'], ['INTEGRAL_CLAMP', 'ctl', 'err', 'inertia', 'math', 'path', 'plant_coeffs', 'qq', 'tip', 'x'], ['DT', 'axes', 'col', 'e', 'float', 'len', 'max', 'payload_kg', 'q', 'r', 'sum', 't', 'tau'], []), [('r', 18, 4.70965824817, 4.673165906835, 0.087703155389, 0.010315376305), ('rows', 18, 4.70965824817, 4.91208886927, -0.062291278431, 0.006030685658), ('x', 18, 4.70965824817, 3.482710795184, 0.002105929691, 0.012163846706), ('_', 15, 4.972692654004, 3.907487517049, -0.067375061578, 0.005332011109), ('p', 12, 5.294620748892, 4.314145063765, -0.338306951573, -0.190681257498), ('axes', 9, 5.70965824817, 6.372483028046, 0.027154459866, 0.008339991372), ('col', 9, 5.70965824817, 6.373216355314, 0.027154459866, 0.008299004647), ('path', 9, 5.70965824817, 6.853067838996, 0.000195121471, 0.005945306992), ('t', 9, 5.70965824817, 5.812781679517, 0.033557068228, 0.006167062347), ('ki', 8, 5.879583249613, 6.33633562413, -0.057038035109, 0.00737210697)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 7.362193588436, 0.002601490963, 0.004709649043), ('KD', 3, 7.294620748892, 10.936574430348, -0.024730870359, 0.004709649043), ('KI_PID', 3, 7.294620748892, 10.90498138236, -0.024371987983, 0.00436832852), ('KP', 3, 7.294620748892, 10.903101314356, -0.024730870359, 0.004709649043), ('T_END', 3, 7.294620748892, 7.70765922068, -0.002212536221, 0.004709649043), ('abs', 3, 7.294620748892, 8.872313657622, -0.010724447854, 0.00552507244), ('ax', 3, 7.294620748892, 11.440017571056, -0.024156499779, 0.008611091491), ('c', 3, 7.294620748892, 11.729390537526, -0.02758948186, 0.006312778134), ('default', 3, 7.294620748892, 10.08803534168, -0.018229108779, 0.004848497954), ('err', 3, 7.294620748892, 7.049481552125, 0.002251713306, 0.005866471011)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-dmc inventory")
 if any("identifier-dmc" in t for t in md_texts): p.append("md identifier-dmc anchor divergence")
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
  self.assertTrue(problems(src,["identifier-dmc"]))
if __name__=="__main__": unittest.main()
