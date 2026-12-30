import ast,collections,math,os,unittest
# Distinct case-sensitively; DEFLATE-model dynamic-Huffman LZ77 parse profile.
# Prefix rule: token crossing k counted in first prefix >= its end position; header labelled separately.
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
 Blz0,def_header,def_payload,lz_tokens,def_tok_charges,def_ll_freq,def_ll_len,def_dist_freq,def_dist_len,lzdec_ok,def_syms,def_len_syms=deflate(x)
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
 alloc=[def_header/N if N else 0.0]*N
 for (start,kind,val,ell,charge),(c1,c2) in zip(lz_tokens,def_tok_charges):
  for j in range(start,start+ell): alloc[j]+=(c1+c2)/ell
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
 _lo_freq=[freq[s] for s in def_syms]+[0]*15+[1]
 _lo_len=pm_lengths(_lo_freq,15)
 lit_only=def_header+sum(f*l for f,l in zip(_lo_freq,_lo_len))
 stored=3+32+8*N
 def kraft(lengths): return sum(2.0**-l for l in lengths if l>0)
 def wmean(freqs,lengths):
  tot=sum(freqs)
  return sum(f*l for f,l in zip(freqs,lengths))/tot if tot else 0.0
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  def_header,def_payload,def_header/Blz0 if Blz0 else 0.0,
  def_payload/Blz0 if Blz0 else 0.0,def_payload/N if N else 0.0,
  len(lz_tokens),len(lits),len(lits)/len(lz_tokens) if lz_tokens else 0.0,
  len(matches),len(matches)/len(lz_tokens) if lz_tokens else 0.0,
  len(lits),covered_match,
  kraft(def_ll_len),kraft(def_dist_len),
  wmean(def_ll_freq,def_ll_len),wmean(def_dist_freq,def_dist_len),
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
  Blzss0/N if N else 0.0))
 totals=(Blzss0,Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
 comp_rows=[tuple(r12(v) for v in (Blz0-Tx,Blz0/Tx if Tx else 0.0,Tx-Blz0)) for Tx in totals]
 def top_counts(counter,reverse=True):
  items=sorted(counter.items(),key=lambda kv:(-kv[1],kv[0])) if reverse else sorted(counter.items(),key=lambda kv:(kv[1],kv[0]))
  return [(k,c,def_ll_len[def_syms.index(k)]) for k,c in items[:10]]
 def dist_counts(vals):
  out=[]
  for l in sorted(set(vals)):
   c=sum(1 for v in vals if v==l)
   out.append((l,c,r12(c/len(vals)) if vals else 0.0))
  return out
 len_table=[(l,def_ll_freq[V+j],def_ll_len[V+j]) for j,l in enumerate(def_len_syms) if def_ll_freq[V+j]>0]
 dist_table=[(d+1,def_dist_freq[d],def_dist_len[d]) for d in range(64) if def_dist_freq[d]>0]
 dist=(dist_counts([t[3] for t in matches]),dist_counts([t[2] for t in matches]),
  stats([t[3] for t in matches]),stats([t[2] for t in matches]),
  dist_counts(def_ll_len),dist_counts(def_dist_len),
  top_counts(lit_counts),top_counts(lit_counts,False),
  len_table,dist_table,lzdec_ok)
 cum=0; tok_rows=[]
 for idx,((start,kind,val,ell,charge),(c1,c2)) in enumerate(zip(lz_tokens,def_tok_charges)):
  cum+=c1+c2
  tok_rows.append((idx+1,start+1,kind,val if kind=="lit" else (ell,val),c1,c2,c1+c2,cum))
 cw_top=tok_rows[:10]; cw_bot=tok_rows[-10:]
 max_ids=(); min_ids=()
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  inside=[(t,c) for t,c in zip(lz_tokens,def_tok_charges) if t[0]+t[3]<=k]
  payk=sum(c[0]+c[1] for t,c in inside)
  row=[k,len(inside),payk,payk/k if k else 0.0,(def_header+payk)/k if k else 0.0]
  row+=[payk/k-prev,(payk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=payk/k
 merges=pref
 def var_row(seq,**kw):
  out=deflate(seq,**kw)
  B2,header,payload,toks=out[0],out[1],out[2],out[3]
  ok2=out[9]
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
 fulls=[var_row(x,W=16),var_row(x,W=32),var_row(x,W=128),var_row(x,W=256),
  var_row(x,Lmax=4),var_row(x,Lmax=8),var_row(x,Lmax=32),
  var_row(x,min_match=3),var_row(x,min_match=4),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),
  var_row(x,header_mode="none"),var_row(x,header_mode="3only"),
  var_row(x,entry_width=3),var_row(x,entry_width=5),
  var_row(x,max_len=8),var_row(x,max_len=10),var_row(x,max_len=12),
  var_row(x,fixed_ll=True,fixed_dist=True),
  var_row(x,fixed_dist=True),var_row(x,fixed_ll=True),
  var_row(x,combined=True),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Blz0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Blz0/(2*N) if N else 0.0))]
 dd+=[tuple(r12(v) for v in (V1,3+4*(V1+16)+4*64)),
  tuple(r12(v) for v in (V-V1,3+4*(V-V1+16)+4*64))]
 grids=[]
 neigh=()
 sens=[]
 hap_ids=sorted(v for v,f in freq.items() if f==1)
 seqs=[x+["\x00newhapax"]]
 if hap_ids:
  _i=x.index(hap_ids[0]); seqs.append(x[:_i]+x[_i+1:])
 else: seqs.append(list(x))
 for seq2 in seqs:
  out=deflate(seq2); B2=out[0]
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
 ent_comps=[(Blzss0/N)*math.log(2),(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=deflate(seq2); B2=out[0]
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 2733, 7.676966292135, 1.613080520412, 1.266014331591, 0.789880473741, 574.256665266521, 723, 2010, 0.264544456641, 0.735455543359, 5.64606741573, 295, 253, 0.857627118644, 42, 0.142372881356, 253, 103, 1.0, 1.0, 6.158783783784, 4.452380952381, 2492, -241, 2909, 176, 2883, 150, 2848, 115, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374, 7.325842696629, 0.915730337079, 7.289613960616, 14, 6.134831460674, 269, 6.095505617978, 2158, 6.193820224719, 19, 6.112359550562, 7.738764044944, 7.938202247191, 8.696629213483, 7.72191011236, 6.983146067416, 6.935393258427, 6.983146067416), [(247, 1.099356395817, -247), (264, 1.106925880923, -264), (247, 1.099356395817, -247), (-16, 0.99417970171, 16), (-22, 0.992014519056, 22), (-93, 0.967091295117, 93), (-363, 0.882751937984, 363), (557, 1.255974264706, -557), (528, 1.239455782313, -528), (557.0, 1.255974264706, -557.0), (411, 1.177002583979, -411), (241, 1.096709470305, -241), (-115, 0.959620786517, 115), (574.256665266521, 1.266014331591, -574.256665266521), (572.256665266521, 1.264842499369, -572.256665266521), (563, 1.259447004608, -563), (549, 1.251373626374, -549), (137.897430020558, 1.053137564432, -137.897430020558), (125, 1.047929447853, -125), (496.325943202782, 1.221903563326, -496.325943202782), (361.469905686912, 1.152420543409, -361.469905686912), (596.198425932584, 1.279014407874, -596.198425932584), (-87, 0.96914893617, 87)], ([(2, 25, 0.595238095238), (3, 15, 0.357142857143), (4, 2, 0.047619047619)], [(1, 1, 0.02380952381), (2, 4, 0.095238095238), (3, 3, 0.071428571429), (4, 2, 0.047619047619), (5, 1, 0.02380952381), (7, 2, 0.047619047619), (9, 1, 0.02380952381), (10, 1, 0.02380952381), (11, 1, 0.02380952381), (17, 5, 0.119047619048), (19, 2, 0.047619047619), (21, 2, 0.047619047619), (22, 1, 0.02380952381), (24, 4, 0.095238095238), (32, 1, 0.02380952381), (34, 1, 0.02380952381), (35, 1, 0.02380952381), (37, 2, 0.047619047619), (39, 1, 0.02380952381), (42, 1, 0.02380952381), (43, 1, 0.02380952381), (44, 1, 0.02380952381), (50, 1, 0.02380952381), (51, 1, 0.02380952381), (62, 1, 0.02380952381)], (2.452380952381, 2.0, 0.58563685125, 2, 4), (20.571428571429, 18.0, 15.977875860289, 1, 62), [(0, 12, 0.103448275862), (4, 3, 0.025862068966), (5, 3, 0.025862068966), (6, 15, 0.129310344828), (7, 41, 0.353448275862), (8, 42, 0.362068965517)], [(0, 39, 0.609375), (3, 1, 0.015625), (4, 4, 0.0625), (5, 20, 0.3125)], [('rel', 15, 4), ('errors', 13, 5), ('REQUIRED', 7, 6), ('root', 7, 5), ('str', 7, 5), ('path', 6, 6), ('warnings', 6, 6), ('Path', 5, 6), ('main', 5, 6), ('print', 5, 6)], [('ArgumentParser', 1, 8), ('JSONDecodeError', 1, 8), ('OSError', 1, 8), ('TemporaryDirectory', 1, 8), ('_', 1, 8), ('__doc__', 1, 8), ('__file__', 1, 8), ('__name__', 1, 8), ('action', 1, 8), ('add_argument', 1, 8)], [(2, 25, 4), (3, 15, 4), (4, 2, 7)], [(1, 1, 5), (2, 4, 4), (3, 3, 4), (4, 2, 5), (5, 1, 5), (7, 2, 5), (9, 1, 5), (10, 1, 5), (11, 1, 5), (17, 5, 3), (19, 2, 5), (21, 2, 5), (22, 1, 5), (24, 4, 4), (32, 1, 5), (34, 1, 5), (35, 1, 5), (37, 2, 4), (39, 1, 5), (42, 1, 5), (43, 1, 5), (44, 1, 5), (50, 1, 5), (51, 1, 5), (62, 1, 5)], True), [(1, 1, 'lit', 'EXPECTED_SUBSCRIBE', 6, 0, 6, 6), (2, 2, 'lit', 'EXPECTED_PUBLISH', 7, 0, 7, 13), (3, 3, 'lit', 'EXPECTED_SUBSCRIBE', 6, 0, 6, 19), (4, 4, 'lit', 'ROS2_ARTIFACT_NAMES', 7, 0, 7, 26), (5, 5, 'lit', 'ROS2_ARTIFACT_SUFFIXES', 7, 0, 7, 33), (6, 6, 'lit', 'REQUIRED', 6, 0, 6, 39), (7, 7, 'lit', 'read', 8, 0, 8, 47), (8, 8, 'lit', 'root', 5, 0, 5, 52), (9, 9, 'lit', 'Path', 6, 0, 6, 58), (10, 10, 'lit', 'rel', 4, 0, 4, 62)], [(286, 346, 'lit', 'warning', 7, 0, 7, 1938), (287, 347, 'lit', 'errors', 5, 0, 5, 1943), (288, 348, 'lit', 'error', 7, 0, 7, 1950), (289, 349, 'match', (2, 51), 4, 5, 9, 1959), (290, 351, 'lit', 'error', 7, 0, 7, 1966), (291, 352, 'lit', 'print', 6, 0, 6, 1972), (292, 353, 'lit', '__name__', 8, 0, 8, 1980), (293, 354, 'lit', 'exit', 8, 0, 8, 1988), (294, 355, 'lit', 'sys', 8, 0, 8, 1996), (295, 356, 'lit', 'main', 6, 0, 6, 2002)], (), (), [(1, 1, 6, 6.0, 729.0, 0.0, 0.0), (2, 2, 13, 6.5, 368.0, 0.5, 1.083333333333), (4, 4, 26, 6.5, 187.25, 0.0, 1.0), (8, 8, 52, 6.5, 96.875, 0.0, 1.0), (16, 16, 95, 5.9375, 51.125, -0.5625, 0.913461538462), (32, 28, 174, 5.4375, 28.03125, -0.5, 0.915789473684), (64, 55, 350, 5.46875, 16.765625, 0.03125, 1.005747126437), (128, 99, 672, 5.25, 10.8984375, -0.21875, 0.96), (256, 211, 1404, 5.484375, 8.30859375, 0.234375, 1.044642857143), (356, 295, 2002, 5.623595505618, 7.654494382022, 0.139220505618, 1.025384935497)], [(7.460674157303, 531, 2125, 333, 316, 17, -0.216292134831, 0.971825832419, 1), (7.412921348315, 595, 2044, 308, 277, 31, -0.26404494382, 0.965605561654, 1), (8.387640449438, 979, 2007, 293, 249, 44, 0.710674157303, 1.09257226491, 1), (9.786516853933, 1491, 1993, 283, 229, 54, 2.109550561798, 1.274789608489, 1), (7.542134831461, 675, 2010, 295, 253, 42, -0.134831460674, 0.982436882547, 1), (7.587078651685, 691, 2010, 295, 253, 42, -0.089887640449, 0.988291255031, 1), (7.856741573034, 787, 2010, 295, 253, 42, 0.179775280899, 1.023417489938, 1), (7.738764044944, 719, 2036, 318, 300, 18, 0.061797752809, 1.008049762166, 1), (8.092696629213, 715, 2166, 350, 348, 2, 0.415730337079, 1.054152945481, 1), (7.702247191011, 723, 2019, 298, 256, 42, 0.025280898876, 1.003293084523, 1), (7.662921348315, 723, 2005, 295, 254, 41, -0.01404494382, 0.998170508599, 1), (7.699438202247, 723, 2018, 295, 253, 42, 0.022471910112, 1.002927186242, 1), (5.64606741573, 0, 2010, 295, 253, 42, -2.030898876404, 0.735455543359, 1), (5.654494382022, 3, 2010, 295, 253, 42, -2.022471910112, 0.7365532382, 1), (7.171348314607, 543, 2010, 295, 253, 42, -0.505617977528, 0.93413830955, 1), (8.182584269663, 903, 2010, 295, 253, 42, 0.505617977528, 1.06586169045, 1), (7.676966292135, 723, 2010, 295, 253, 42, 0.0, 1.0, 1), (7.676966292135, 723, 2010, 295, 253, 42, 0.0, 1.0, 1), (7.676966292135, 723, 2010, 295, 253, 42, 0.0, 1.0, 1), (8.558988764045, 723, 2324, 295, 253, 42, 0.88202247191, 1.114892060007, 1), (7.859550561798, 723, 2075, 295, 253, 42, 0.182584269663, 1.023783388218, 1), (8.376404494382, 723, 2259, 295, 253, 42, 0.699438202247, 1.091108671789, 1), (8.199438202247, 723, 2196, 295, 253, 42, 0.522471910112, 1.068057080132, 1), (7.654494382022, 723, 2002, 295, 254, 41, -0.022471910112, 0.997072813758, 1), (6.856741573034, 599, 1842, 280, 226, 54, -0.820224719101, 0.893157702159, 1), (7.024691358025, 595, 1681, 258, 212, 46, -0.65227493411, 0.915034805509, 1), (6.856741573034, 599, 1842, 280, 226, 54, -0.820224719101, 0.893157702159, 1), (6.539325842697, 727, 1601, 226, 167, 59, -1.137640449438, 0.851811196487, 1), (7.460674157303, 727, 1929, 282, 232, 50, -0.216292134831, 0.971825832419, 1), (7.64606741573, 727, 1995, 290, 242, 48, -0.030898876404, 0.995975118917, 1)], 0.5979897507806657, [], [(7.694677871148, 0.017711579014, 1.002307106524), (7.656338028169, -0.020628263966, 0.997312966714)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.840348008067, 4.807248283153, 4.840348008067, 5.352420222919, 5.364102478771, 5.502342506355, 6.028044019701, 4.236764789041, 4.293229025659, 13.169796430639, 4.225082533188, 1495.811615648362, 4.252341130177, 186.456591570625, 5.052775364172, 9.704060527839, 5.077887210394, 0.634735901299, 4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.919260295692, 1.151595912307, -0.693820224719, 0.909623124771, 12.308229016769), (0.871507486704, 1.143720960373, -0.741573033708, 0.903402854007, 11.668853518902), (0.919260295692, 1.151595912307, -0.693820224719, 0.909623124771, 12.308229016769), (1.658024340636, 1.273426051059, 0.044943820225, 1.005854372484, 22.199744072005), (1.674878273221, 1.27620544586, 0.061797752809, 1.008049762166, 22.425406012429), (1.874316475468, 1.309094950998, 0.261235955056, 1.034028540066, 25.095738974108), (2.63274344176, 1.434167717017, 1.019662921348, 1.132821075741, 35.250526293172), (0.048473778839, 1.007993847619, -1.564606741573, 0.796194657885, 0.649028761547), (0.129934452996, 1.021427589154, -1.483146067416, 0.806805708013, 1.739728140262), (12.936114228277, 3.133304405007, 11.323033707865, 2.474935967801, 173.205192538823), (0.031619846254, 1.005214452819, -1.581460674157, 0.793999268203, 0.423366821124), (2151.936114228277, 355.877416105537, 2150.323033707865, 281.100622027076, 28812.864699464484), (0.070945688951, 1.011699707353, -1.542134831461, 0.799121844127, 0.949911348779), (262.936114228277, 44.360993944573, 261.323033707865, 35.03988291255, 3520.523975489461), (1.225728188893, 1.202135764926, -0.387352331518, 0.949543567501, 16.411611957897), (7.936114228277, 2.308750614216, 6.323033707865, 1.823637028906, 106.25881687981), (1.261956924906, 1.208110273249, -0.351123595506, 0.954262714965, 16.896688472049), (-5.148155434645, 0.151013784156, -6.761235955056, 0.119282839371, -68.930069535741), (0.218906522651, 1.036100040616, -1.394173997761, 0.818395190925, 2.93099965992), (0.597715616797, 1.098569735529, -1.015364903615, 0.867738783137, 8.002978843865), (-4.061076782959, 0.330284748783, -5.674157303371, 0.260885473838, -54.374874378416), (-0.061634159174, 0.989835864082, -1.674714679586, 0.781852021247, -0.825236714702), (-5.178731710099, 0.145971427389, -6.79181223051, 0.115299980219, -69.339463700301), (1.857462542883, 1.306315556197, 0.244382022472, 1.031833150384, 24.870077033685), (-1.183196576925, 0.804878155449, -2.796277097337, 0.63575753873, -15.842144503458), (0.048473778839, 1.007993847619, -1.564606741573, 0.796194657885, 0.649028761547), (-6.015411992885, 0.007993847619, -7.628492513296, 0.006314184144, -80.542006203878), (0.458586138389, 1.075625787763, -1.154494382022, 0.849615806806, 6.140135978523), (0.936114228277, 1.154375307108, -0.676966292135, 0.911818514453, 12.533890957192), (-0.0, 1.0, -1.613080520412, 0.789880473741, -0.0), (0.005617977528, 1.000926464933, -1.607462542883, 0.790612270301, 0.075220646808), (0.478011526451, 1.078829243235, -1.13506899396, 0.852146153732, 6.400227843829), (-0.552504742093, 0.908886024095, -2.165585262505, 0.717911323289, -7.397638003508), (0.209358937095, 1.034525541044, -1.403721583317, 0.817151524456, 2.803164410067), (-0.200160245632, 0.96699142214, -1.813240766044, 0.763807642623, -2.68000059922), (0.185427390534, 1.030578971556, -1.427653129878, 0.81403420628, 2.48273834883), (0.105689165948, 1.017429280486, -1.507391354464, 0.803647522068, 1.415101321329), (0.0, 1.0, -1.613080520412, 0.789880473741, 0.0), (0.132422115864, 1.021837831524, -1.480658404548, 0.80712975045, 1.773036142836), (-0.386176480156, 0.936315343875, -1.999257000568, 0.73957720739, -5.170623142241), (0.323094682086, 1.05328178898, -1.289985838325, 0.831966718462, 4.326003592074), (-0.179917979484, 0.970329589597, -1.792998499895, 0.766444395916, -2.408971328464), (0.068375938267, 1.011275927819, -1.544704582145, 0.798787108949, 0.915504249847), (-0.03606102124, 0.994053149647, -1.649141541651, 0.785183172767, -0.482830934911), (-0.165055669796, 0.972780544356, -1.778136190207, 0.768380357221, -2.209975774957), (0.194371837518, 1.03205400709, -1.418708682893, 0.815199308046, 2.602498010404), (0.20059945091, 1.033081007536, -1.412481069501, 0.816010515645, 2.685881239524), (0.182542676731, 1.030103251216, -1.430537843681, 0.813658444072, 2.444114122042), (0.286619376895, 1.047266618747, -1.326461143516, 0.827215452948, 3.837625695358), (0.23295597089, 1.038416945777, -1.380124549521, 0.820225269071, 3.119111587846), (0.300947414782, 1.049629466338, -1.312133105629, 0.829081820123, 4.029467736727), (-5.989199129604, 0.012316630776, -7.602279650016, 0.009728666152, -80.191034965426), (0.283846761709, 1.046809384674, -1.329233758703, 0.826854292683, 3.80050238779), (-6.032763373653, 0.005132418261, -7.645843894065, 0.004053996968, -80.774328614906), (-4.652313128904, 0.232783514723, -6.265393649316, 0.183871152888, -62.291100482196), (-0.529216437397, 0.912726516079, -2.142296957808, 0.720944852916, -7.085824484574), (-5.970677946048, 0.015370973198, -7.583758466459, 0.012141231592, -79.94304974302)], [(55.363120125424, 1.827578215845, -82.382241562793, 0.597434572272), (53.768917226873, 1.803747774434, -83.976444461343, 0.589644410709), (64.253372458864, 1.960471361098, -73.491989229353, 0.640877287174), (114.682513718101, 2.71429554325, -23.062847970115, 0.887302104415), (80.511444023072, 2.203500038451, -57.233917665145, 0.720323262534), (54.102250560206, 1.808730503093, -83.64311112801, 0.591273262672), (54.102250560206, 1.808730503093, -83.64311112801, 0.591273262672), (65.012362919757, 1.971816891662, -72.732998768459, 0.644586136481), (74.026225872756, 2.106557791445, -63.71913581546, 0.688632881585), (48.870747454563, 1.730529021736, -88.874614233653, 0.565709230358), (42.978793770083, 1.642455002298, -94.766567918133, 0.536917869379), (-50.046486925309, 0.251895805996, -187.791848613525, 0.082344636092), (-61.597760039762, 0.079225227222, -199.343121727978, 0.025898694419), (-66.616850563389, 0.004198928645, -204.362212251605, 0.001372628059)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.117794041851, 0.117794041851, 10.030898876404, 253.15625, 10.030898876404), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.14828917981, 0.266083221661, 8.78452206481, 151.95652173913, 8.78452206481), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.127693364945, 0.393776586606, 8.284867130373, 152.785714285714, 8.284867130373), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.11898567158, 0.512762258186, 8.105898876404, 188.5, 8.105898876404), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.097613991685, 0.610376249871, 7.599946495452, 91.285714285714, 7.599946495452), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.01303439508, 0.623410644951, 5.919787765293, 7.0, 5.919787765293), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.038323884136, 0.661734529086, 7.459470304976, 129.5, 7.459470304976), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.043056042332, 0.704790571419, 7.332982209738, 72.0, 7.332982209738), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.045249974229, 0.750040545648, 6.850343320849, 145.5, 6.850343320849), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.750040545648, 0.0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.249959454352, 1.0, 6.365789842137, 16.857142857143, 6.365789842137)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (5, 2, 37.904494382022, 0.013869189309), 0.059908607, 0.014253212128, 7.678873239437, 0.001906947302, 1.000248398551, 6.063201619417, -0.000684152306, 0.001906947302, 7.7150997151, 0.038133422965, 1.004967251583, 6.042198655586, -0.021687116137, 0.038133422965), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (4, 0, 32.123595505618, 0.011753968352), 0.050434116514, 0.011999079885, 7.681690140845, 0.00472384871, 1.00061532753, 6.062174780046, -0.001710991677, 0.00472384871, 7.6875, 0.010533707865, 1.001372118551, 6.042903872357, -0.020981899366, 0.010533707865), ('Path', 8, 0.022471910112, 5.475733430966, (8, 3, 59.747191011236, 0.021861394442), 0.085291891892, 0.020292300035, 7.687323943662, 0.010357651527, 1.00134918549, 6.065282957646, 0.001397185922, 0.010357651527, 7.706896551724, 0.029930259589, 1.003898709262, 6.044616580071, -0.019269191652, 0.029930259589), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (11, 4, 75.673220973783, 0.027688701417), 0.107436488872, 0.025560852487, 7.681690140845, 0.00472384871, 1.00061532753, 6.066651834577, 0.002766062854, 0.00472384871, 7.753623188406, 0.076656896271, 1.00998531104, 6.052006120113, -0.01187965161, 0.076656896271), ('_', 3, 0.008426966292, 6.890770930245, (3, 2, 19.426029962547, 0.007107950956), 0.040249874513, 0.009576086447, 7.701408450704, 0.024442158569, 1.003183830388, 6.060793864566, -0.003091907158, 0.024442158569, 7.722379603399, 0.045413311265, 1.005915528288, 6.044649361406, -0.019236410317, 0.045413311265), ('append', 16, 0.044943820225, 4.475733430966, (15, 12, 96.577715355805, 0.035337619962), 0.139431101511, 0.033172880603, 7.692957746479, 0.015991454344, 1.002083043449, 6.0682354239, 0.004349652177, 0.015991454344, 7.832352941176, 0.155386649042, 1.020240631928, 6.072279857636, 0.008394085913, 0.155386649042), ('args', 4, 0.011235955056, 6.475733430966, (4, 1, 33.623595505618, 0.012302815772), 0.050434116514, 0.011999079885, 7.67323943662, -0.003726855515, 0.999514540592, 6.062174780046, -0.001710991677, -0.003726855515, 7.667613636364, -0.009352655771, 0.998781725044, 6.042903872357, -0.020981899366, -0.009352655771), ('artifacts', 4, 0.011235955056, 6.475733430966, (4, 1, 32.123595505618, 0.011753968352), 0.050434116514, 0.011999079885, 7.67323943662, -0.003726855515, 0.999514540592, 6.062174780046, -0.001710991677, -0.003726855515, 7.676136363636, -0.000829928498, 0.99989189369, 6.042903872357, -0.020981899366, -0.000829928498), ('base', 5, 0.01404494382, 6.153805336079, (5, 1, 37.154494382022, 0.013594765599), 0.059908607, 0.014253212128, 7.681690140845, 0.00472384871, 1.00061532753, 6.063201619417, -0.000684152306, 0.00472384871, 7.698005698006, 0.021039405871, 1.002740588544, 6.042198655586, -0.021687116137, 0.021039405871), ('bool', 3, 0.008426966292, 6.890770930245, (3, 1, 22.75936329588, 0.00832761189), 0.040249874513, 0.009576086447, 7.678873239437, 0.001906947302, 1.000248398551, 6.060793864566, -0.003091907158, 0.001906947302, 7.665722379603, -0.011243912531, 0.99853537034, 6.044649361406, -0.019236410317, -0.011243912531), ('check', 5, 0.01404494382, 6.153805336079, (5, 2, 36.487827715356, 0.013350833412), 0.059908607, 0.014253212128, 7.684507042254, 0.007540750119, 1.00098225651, 6.063201619417, -0.000684152306, 0.007540750119, 7.692307692308, 0.015341400173, 1.001998367531, 6.042198655586, -0.021687116137, 0.015341400173), ('documented', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.695774647887, 0.018808355752, 1.002449972429, 6.060793864566, -0.003091907158, 0.018808355752, 7.671388101983, -0.005578190152, 0.999273386135, 6.044649361406, -0.019236410317, -0.005578190152), ('dst', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.67323943662, -0.003726855515, 0.999514540592, 6.060793864566, -0.003091907158, -0.003726855515, 7.657223796034, -0.019742496101, 0.997428346648, 6.044649361406, -0.019236410317, -0.019742496101), ('errors', 23, 0.064606741573, 3.952171474909, (23, 10, 145.294007490637, 0.053162827476), 0.176986066975, 0.04210780525, 7.69014084507, 0.013174552936, 1.001716114469, 6.069750320557, 0.005864548834, 0.013174552936, 7.864864864865, 0.18789857273, 1.024475628208, 6.113384848449, 0.049499076726, 0.18789857273), ('failures', 5, 0.01404494382, 6.153805336079, (5, 2, 40.154494382022, 0.01469246044), 0.059908607, 0.014253212128, 7.678873239437, 0.001906947302, 1.000248398551, 6.063201619417, -0.000684152306, 0.001906947302, 7.695156695157, 0.018190403022, 1.002369478037, 6.042198655586, -0.021687116137, 0.018190403022), ('findall', 3, 0.008426966292, 6.890770930245, (3, 2, 19.426029962547, 0.007107950956), 0.040249874513, 0.009576086447, 7.732394366197, 0.055428074062, 1.007220049164, 6.060793864566, -0.003091907158, 0.055428074062, 7.702549575071, 0.025583282936, 1.003332473006, 6.044649361406, -0.019236410317, 0.025583282936), ('list', 7, 0.019662921348, 5.668378508909, (7, 4, 51.216292134831, 0.018739953214), 0.077256022676, 0.018380438714, 7.701408450704, 0.024442158569, 1.003183830388, 6.064700405264, 0.000814633541, 0.024442158569, 7.696275071633, 0.019308779498, 1.00251515752, 6.043168377395, -0.020717394328, 0.019308779498), ('main', 5, 0.01404494382, 6.153805336079, (5, 0, 40.154494382022, 0.01469246044), 0.059908607, 0.014253212128, 7.695774647887, 0.018808355752, 1.002449972429, 6.063201619417, -0.000684152306, 0.018808355752, 7.683760683761, 0.006794391626, 1.000885036011, 6.042198655586, -0.021687116137, 0.006794391626), ('missing', 4, 0.011235955056, 6.475733430966, (4, 0, 32.123595505618, 0.011753968352), 0.050434116514, 0.011999079885, 7.698591549296, 0.021625257161, 1.002816901408, 6.062174780046, -0.001710991677, 0.021625257161, 7.670454545455, -0.00651174668, 0.999151781259, 6.042903872357, -0.020981899366, -0.00651174668), ('name', 4, 0.011235955056, 6.475733430966, (4, 0, 32.123595505618, 0.011753968352), 0.050434116514, 0.011999079885, 7.676056338028, -0.000909954107, 0.999881469571, 6.062174780046, -0.001710991677, -0.000909954107, 7.653409090909, -0.023557201226, 0.996931443968, 6.042903872357, -0.020981899366, -0.023557201226), ('needle', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.67323943662, -0.003726855515, 0.999514540592, 6.060793864566, -0.003091907158, -0.003726855515, 7.645892351275, -0.03107394086, 0.995952315058, 6.044649361406, -0.019236410317, -0.03107394086), ('ok', 9, 0.025280898876, 5.305808429524, (9, 5, 62.944756554307, 0.023031378176), 0.092975717364, 0.022120404542, 7.667605633803, -0.009360658332, 0.998780682632, 6.065792280089, 0.001906508366, -0.009360658332, 7.731988472622, 0.055022180488, 1.007167177553, 6.046606141692, -0.017279630031, 0.055022180488), ('parser', 4, 0.011235955056, 6.475733430966, (4, 1, 33.623595505618, 0.012302815772), 0.050434116514, 0.011999079885, 7.67323943662, -0.003726855515, 0.999514540592, 6.062174780046, -0.001710991677, -0.003726855515, 7.676136363636, -0.000829928498, 0.99989189369, 6.042903872357, -0.020981899366, -0.000829928498), ('path', 8, 0.022471910112, 5.475733430966, (7, 2, 57.580524344569, 0.021068614835), 0.085291891892, 0.020292300035, 7.676056338028, -0.000909954107, 0.999881469571, 6.065282957646, 0.001397185922, -0.000909954107, 7.704022988506, 0.027056696371, 1.003524399527, 6.044616580071, -0.019269191652, 0.027056696371), ('print', 7, 0.019662921348, 5.668378508909, (7, 2, 53.216292134831, 0.019471749775), 0.077256022676, 0.018380438714, 7.678873239437, 0.001906947302, 1.000248398551, 6.064700405264, 0.000814633541, 0.001906947302, 7.690544412607, 0.013578120473, 1.001768683091, 6.043168377395, -0.020717394328, 0.013578120473), ('published', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.684507042254, 0.007540750119, 1.00098225651, 6.060793864566, -0.003091907158, 0.007540750119, 7.688385269122, 0.011418976987, 1.001487433519, 6.044649361406, -0.019236410317, 0.011418976987), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (4, 1, 32.123595505618, 0.011753968352), 0.050434116514, 0.011999079885, 7.670422535211, -0.006543756924, 0.999147611612, 6.062174780046, -0.001710991677, -0.006543756924, 7.681818181818, 0.004851889683, 1.00063200612, 6.042903872357, -0.020981899366, 0.004851889683), ('re', 5, 0.01404494382, 6.153805336079, (5, 3, 33.987827715356, 0.012436087711), 0.059908607, 0.014253212128, 7.712676056338, 0.035709764203, 1.004651546307, 6.063201619417, -0.000684152306, 0.035709764203, 7.7150997151, 0.038133422965, 1.004967251583, 6.042198655586, -0.021687116137, 0.038133422965), ('read', 6, 0.016853932584, 5.890770930245, (6, 5, 35.51872659176, 0.012996240978), 0.068817493173, 0.016372778094, 7.687323943662, 0.010357651527, 1.00134918549, 6.064019912531, 0.000134140808, 0.010357651527, 7.754285714286, 0.077319422151, 1.010071611521, 6.042331135586, -0.021554636137, 0.077319422151), ('read_text', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.678873239437, 0.001906947302, 1.000248398551, 6.060793864566, -0.003091907158, 0.001906947302, 7.651558073654, -0.02540821848, 0.996690330853, 6.044649361406, -0.019236410317, -0.02540821848), ('rel', 16, 0.044943820225, 4.475733430966, (16, 1, 96.994382022472, 0.035490077579), 0.139431101511, 0.033172880603, 7.687323943662, 0.010357651527, 1.00134918549, 6.0682354239, 0.004349652177, 0.010357651527, 7.761764705882, 0.084798413748, 1.011045823379, 6.072279857636, 0.008394085913, 0.084798413748), ('replace', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.678873239437, 0.001906947302, 1.000248398551, 6.060793864566, -0.003091907158, 0.001906947302, 7.668555240793, -0.008411051342, 0.998904378237, 6.044649361406, -0.019236410317, -0.008411051342), ('root', 15, 0.042134831461, 4.568842835358, (15, 8, 94.296816479401, 0.034503042986), 0.133435977377, 0.031746545051, 7.695774647887, 0.018808355752, 1.002449972429, 6.067964294208, 0.004078522485, 0.018808355752, 7.785923753666, 0.108957461531, 1.014192775816, 6.067544621821, 0.003658850097, 0.108957461531), ('s', 5, 0.01404494382, 6.153805336079, (5, 0, 40.154494382022, 0.01469246044), 0.059908607, 0.014253212128, 7.698591549296, 0.021625257161, 1.002816901408, 6.063201619417, -0.000684152306, 0.021625257161, 7.669515669516, -0.007450622619, 0.999029483479, 6.042198655586, -0.021687116137, -0.007450622619), ('sdf', 4, 0.011235955056, 6.475733430966, (4, 1, 33.123595505618, 0.012119866632), 0.050434116514, 0.011999079885, 7.695774647887, 0.018808355752, 1.002449972429, 6.062174780046, -0.001710991677, 0.018808355752, 7.696022727273, 0.019056435138, 1.002482287197, 6.042903872357, -0.020981899366, 0.019056435138), ('self_test', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.678873239437, 0.001906947302, 1.000248398551, 6.060793864566, -0.003091907158, 0.001906947302, 7.662889518414, -0.014076773721, 0.998166362442, 6.044649361406, -0.019236410317, -0.014076773721), ('set', 3, 0.008426966292, 6.890770930245, (3, 2, 19.426029962547, 0.007107950956), 0.040249874513, 0.009576086447, 7.712676056338, 0.035709764203, 1.004651546307, 6.060793864566, -0.003091907158, 0.035709764203, 7.702549575071, 0.025583282936, 1.003332473006, 6.044649361406, -0.019236410317, 0.025583282936), ('shutil', 3, 0.008426966292, 6.890770930245, (3, 1, 23.092696629213, 0.008449577984), 0.040249874513, 0.009576086447, 7.67323943662, -0.003726855515, 0.999514540592, 6.060793864566, -0.003091907158, -0.003726855515, 7.699716713881, 0.022750421746, 1.002963465109, 6.044649361406, -0.019236410317, 0.022750421746), ('sorted', 9, 0.025280898876, 5.305808429524, (9, 4, 60.361423220974, 0.022086140952), 0.092975717364, 0.022120404542, 7.712676056338, 0.035709764203, 1.004651546307, 6.065792280089, 0.001906508366, 0.035709764203, 7.694524495677, 0.017558203542, 1.002287127867, 6.046606141692, -0.017279630031, 0.017558203542), ('str', 13, 0.036516853933, 4.775293712825, (12, 6, 86.401685393258, 0.031614228099), 0.120870106332, 0.028756924118, 7.681690140845, 0.00472384871, 1.00061532753, 6.067360847171, 0.003475075448, 0.00472384871, 7.711370262391, 0.034403970256, 1.004481453864, 6.05905587301, -0.004829898713, 0.034403970256), ('subscribed', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.692957746479, 0.015991454344, 1.002083043449, 6.060793864566, -0.003091907158, 0.015991454344, 7.691218130312, 0.014251838177, 1.001856441416, 6.044649361406, -0.019236410317, 0.014251838177), ('target', 3, 0.008426966292, 6.890770930245, (3, 0, 27.092696629213, 0.009913171105), 0.040249874513, 0.009576086447, 7.678873239437, 0.001906947302, 1.000248398551, 6.060793864566, -0.003091907158, 0.001906947302, 7.668555240793, -0.008411051342, 0.998904378237, 6.044649361406, -0.019236410317, -0.008411051342), ('tmp', 4, 0.011235955056, 6.475733430966, (4, 2, 31.123595505618, 0.011388070072), 0.050434116514, 0.011999079885, 7.678873239437, 0.001906947302, 1.000248398551, 6.062174780046, -0.001710991677, 0.001906947302, 7.693181818182, 0.016215526047, 1.002112230982, 6.042903872357, -0.020981899366, 0.016215526047), ('warnings', 13, 0.036516853933, 4.775293712825, (12, 7, 85.901685393258, 0.031431278958), 0.120870106332, 0.028756924118, 7.678873239437, 0.001906947302, 1.000248398551, 6.067360847171, 0.003475075448, 0.001906947302, 7.787172011662, 0.110205719527, 1.014355373638, 6.05905587301, -0.004829898713, 0.110205719527), ('work', 4, 0.011235955056, 6.475733430966, (4, 0, 32.123595505618, 0.011753968352), 0.050434116514, 0.011999079885, 7.676056338028, -0.000909954107, 0.999881469571, 6.062174780046, -0.001710991677, -0.000909954107, 7.673295454545, -0.003670837589, 0.999521837475, 6.042903872357, -0.020981899366, -0.003670837589)], (45, (0.025671642427, 0.016215526047, -0.03107394086, 0.18789857273), (0.009293488773, 0.00472384871, -0.009360658332, 0.055428074062)), ((0, 6, 9, 2, 24, 4), ([], ['bool', 'dst', 'name', 'needle', 'read_text', 'self_test'], ['args', 'artifacts', 'documented', 'missing', 'parser', 'replace', 's', 'target', 'work'], ['main', 'rcl_hits'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'base', 'check', 'failures', 'findall', 'list', 'ok', 'path', 'print', 'published', 're', 'read', 'rel', 'sdf', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'tmp'], ['append', 'errors', 'root', 'warnings']), [('errors', 23, 3.952171474909, 145.294007490637, 0.18789857273, 0.013174552936), ('append', 16, 4.475733430966, 96.577715355805, 0.155386649042, 0.015991454344), ('rel', 16, 4.475733430966, 96.994382022472, 0.084798413748, 0.010357651527), ('root', 15, 4.568842835358, 94.296816479401, 0.108957461531, 0.018808355752), ('str', 13, 4.775293712825, 86.401685393258, 0.034403970256, 0.00472384871), ('warnings', 13, 4.775293712825, 85.901685393258, 0.110205719527, 0.001906947302), ('REQUIRED', 11, 5.016301812329, 75.673220973783, 0.076656896271, 0.00472384871), ('ok', 9, 5.305808429524, 62.944756554307, 0.055022180488, -0.009360658332), ('sorted', 9, 5.305808429524, 60.361423220974, 0.017558203542, 0.035709764203), ('Path', 8, 5.475733430966, 59.747191011236, 0.029930259589, 0.010357651527)], [('_', 3, 6.890770930245, 19.426029962547, 0.045413311265, 0.024442158569), ('bool', 3, 6.890770930245, 22.75936329588, -0.011243912531, 0.001906947302), ('documented', 3, 6.890770930245, 27.092696629213, -0.005578190152, 0.018808355752), ('dst', 3, 6.890770930245, 27.092696629213, -0.019742496101, -0.003726855515), ('findall', 3, 6.890770930245, 19.426029962547, 0.025583282936, 0.055428074062), ('needle', 3, 6.890770930245, 27.092696629213, -0.03107394086, -0.003726855515), ('published', 3, 6.890770930245, 27.092696629213, 0.011418976987, 0.007540750119), ('read_text', 3, 6.890770930245, 27.092696629213, -0.02540821848, 0.001906947302), ('replace', 3, 6.890770930245, 27.092696629213, -0.008411051342, 0.001906947302), ('self_test', 3, 6.890770930245, 27.092696629213, -0.014076773721, 0.001906947302)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-deflate inventory")
 if any("identifier-deflate" in t for t in md_texts): p.append("md identifier-deflate anchor divergence")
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
  self.assertTrue(problems(src,["identifier-deflate"]))
if __name__=="__main__": unittest.main()
