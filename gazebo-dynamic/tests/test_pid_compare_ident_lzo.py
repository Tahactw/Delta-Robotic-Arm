import ast,collections,math,os,unittest
# Distinct case-sensitively; LZO-model element-sequence profile.
# Prefix rule: element crossing k counted in first prefix >= its end position; header/EOS labelled separately.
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
 Blz0,def_header,def_payload,zs_seqs,zs_charges,lz4_split,lzdec_ok,def_syms,lz_tokens,zs_literals,lz4_lit_charge=lzo(x)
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
   for pos,sym in payload: alloc[pos]=lz4_lit_charge[sym]+extra/LL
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
 _lo=lzo(x,min_match=N+1) if N else lzo(x)
 lit_only=_lo[0]
 stored=def_header+8+8*N
 lit_elems=[e for e in zs_seqs if e[0]=="lit"]
 match_elems=[e for e in zs_seqs if e[0]=="match"]
 short_tag=sum(1 for e in lit_elems if len(e[2])<=18)
 ext_tag=len(lit_elems)-short_tag
 copy_counts=[sum(1 for (kind,start,payload,OF),ch in zip(zs_seqs,zs_charges) if kind=="match" and ch[1]==c) for c in ("short","medium","long")]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Blz0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,Blz0-N*Hbits,
  def_header,def_payload,def_header/Blz0 if Blz0 else 0.0,
  def_payload/Blz0 if Blz0 else 0.0,def_payload/N if N else 0.0,
  lz4_split[0],lz4_split[1],lz4_split[2],lz4_split[3],lz4_split[4],
  lz4_split[0]/Blz0 if Blz0 else 0.0,lz4_split[1]/Blz0 if Blz0 else 0.0,
  lz4_split[2]/Blz0 if Blz0 else 0.0,lz4_split[3]/Blz0 if Blz0 else 0.0,
  lz4_split[4]/Blz0 if Blz0 else 0.0,
  len(zs_seqs),len(lit_elems),len(match_elems),
  len(zs_literals),covered_match,short_tag,ext_tag,
  copy_counts[0],copy_counts[1],copy_counts[2],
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
  Bzstd0/N if N else 0.0,Blz40/N if N else 0.0,Bsnap0/N if N else 0.0))
 totals=(Bsnap0,Blz40,Bzstd0,Bbrot0,Bdef0,Blzss0,Blzw0,Blz770,Bah0,Belias0,totals0["gamma"],totals0["omega"],Bpm0,Bgol0,N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N,Lideal,Lideal+2,Btans0,Brans0,Bdmc0,Brep0,Bctw0,Bppm0,Bmtf0,B0)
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
  out=lzo(seq,**kw)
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
 fulls=[var_row(x,W=256),var_row(x,W=1024),var_row(x,W=4096),
  var_row(x,Lmax=16),var_row(x,Lmax=24),var_row(x,Lmax=32),
  var_row(x,min_match=2),var_row(x,min_match=4),var_row(x,min_match=5),
  var_row(x,no_overlap=True),var_row(x,lazy=True),
  var_row(x,tie_largest=True),
  var_row(x,copy_mode="medium"),var_row(x,copy_mode="long"),
  var_row(x,lit_huffman=True),var_row(x,header_excluded=True),
  var_row(x,tag_extended=True),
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
  out=lzo(seq2); B2=out[0]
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
 ent_comps=[(Bsnap0/N)*math.log(2),(Blz40/N)*math.log(2),(Bzstd0/N)*math.log(2),(Bbrot0/N)*math.log(2),(Bdef0/N)*math.log(2),(Blzss0/N)*math.log(2),(Blzw0/N)*math.log(2),(Blz770/N)*math.log(2),(Bah0/N)*math.log(2),(Belias0/N)*math.log(2),(totals0["gamma"]/N)*math.log(2),(totals0["omega"]/N)*math.log(2),(Bpm0/N)*math.log(2),(Bgol0/N)*math.log(2),m_star0*math.log(2),(Btans0/N)*math.log(2),Et0*math.log(2),(Brans0/N)*math.log(2),E0*math.log(2),(Bdmc0/N)*math.log(2),len(states0)*math.log(2),(Brep0/N)*math.log(2),G0N*math.log(2),(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
   out=lzo(seq2); B2=out[0]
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 3632, 7.711252653928, 1.030713537899, 1.154285982014, 0.866336432723, 485.466076350301, 48, 3584, 0.013215859031, 0.986784140969, 7.609341825902, 216, 3040, 304, 24, 0, 0.059471365639, 0.837004405286, 0.083700440529, 0.006607929515, 0.0, 39, 19, 20, 380, 91, 11, 8, 19, 1, 0, 3768, 136, 3840, 208, 3824, 192, 3768, 136, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095, 7.354564755839, 0.91932059448, 8.716850010379, 21, 6.743099787686, 393, 6.711252653928, 3149, 6.791932059448, 28, 6.700636942675, 8.636942675159, 9.097664543524, 9.743099787686, 8.755838641189, 7.48195329087, 7.333333333333, 7.48195329087, 7.91932059448, 12.573248407643, 8.131634819533, 7.745222929936, 7.55838641189), [(72, 1.020224719101, -72), (-16, 0.995614035088, 16), (-198, 0.948302872063, 198), (-2290, 0.613306315434, 2290), (-98, 0.973726541555, 98), (108, 1.030646992054, -108), (178, 1.051534452808, -178), (108, 1.030646992054, -108), (-492, 0.880698351115, 492), (-436, 0.892822025565, 436), (-653, 0.847607934656, 653), (-957, 0.791457833951, 957), (476, 1.15082382763, -476), (433, 1.135354798374, -433), (476.0, 1.15082382763, -476.0), (316, 1.095295536791, -316), (-136, 0.963906581741, 136), (-136, 0.963906581741, 136), (485.466076350301, 1.154285982014, -485.466076350301), (483.466076350301, 1.153552760769, -483.466076350301), (471, 1.149003479911, -471), (456, 1.143576826196, -456), (-473.6363548885, 0.884637529009, 473.6363548885), (168, 1.048498845266, -168), (439.481788252584, 1.13765991581, -439.481788252584), (386.074603928555, 1.118941305427, -386.074603928555), (676.866962991302, 1.229047881945, -676.866962991302), (-617, 0.854789362203, 617)], ([(1, 2, 0.105263157895), (2, 1, 0.052631578947), (5, 1, 0.052631578947), (6, 1, 0.052631578947), (7, 1, 0.052631578947), (8, 2, 0.105263157895), (10, 1, 0.052631578947), (12, 2, 0.105263157895), (19, 1, 0.052631578947), (23, 1, 0.052631578947), (24, 1, 0.052631578947), (26, 1, 0.052631578947), (42, 1, 0.052631578947), (48, 1, 0.052631578947), (53, 1, 0.052631578947), (73, 1, 0.052631578947)], [(3, 9, 0.45), (4, 3, 0.15), (5, 3, 0.15), (6, 3, 0.15), (8, 1, 0.05), (11, 1, 0.05)], [(3, 1, 0.05), (4, 2, 0.1), (6, 1, 0.05), (7, 2, 0.1), (10, 2, 0.1), (11, 2, 0.1), (12, 1, 0.05), (20, 1, 0.05), (25, 1, 0.05), (29, 1, 0.05), (33, 1, 0.05), (34, 1, 0.05), (47, 1, 0.05), (58, 1, 0.05), (95, 1, 0.05), (336, 1, 0.05)], (20.0, 12.0, 19.708400559954, 1, 73), (4.55, 4.0, 2.036541185442, 3, 11), (38.1, 11.5, 71.879691151256, 3, 336), [('rows', 12), ('_', 10), ('x', 9), ('ki', 8), ('max', 8), ('p', 8), ('t', 8), ('axes', 7), ('col', 7), ('path', 7)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], True), [(1, 'lit', 1, 42, 0, 352, 352), (2, 'match', 43, 8, 10, 16, 368), (3, 'lit', 51, 73, 0, 600, 968), (4, 'match', 124, 3, 33, 16, 984), (5, 'lit', 127, 23, 0, 200, 1184), (6, 'match', 150, 5, 11, 16, 1200), (7, 'lit', 155, 26, 0, 224, 1424), (8, 'match', 181, 3, 29, 16, 1440), (9, 'lit', 184, 10, 0, 88, 1528), (10, 'match', 194, 3, 20, 16, 1544)], [(30, 'match', 381, 4, 6, 16, 2936), (31, 'lit', 385, 24, 0, 208, 3144), (32, 'match', 409, 3, 3, 16, 3160), (33, 'lit', 412, 2, 0, 24, 3184), (34, 'match', 414, 11, 11, 24, 3208), (35, 'lit', 425, 12, 0, 104, 3312), (36, 'match', 437, 3, 4, 16, 3328), (37, 'lit', 440, 19, 0, 168, 3496), (38, 'match', 459, 5, 95, 16, 3512), (39, 'lit', 464, 8, 0, 72, 3584)], (), (), [(1, 0, 0, 0.0, 48.0, 0.0, 0.0), (2, 0, 0, 0.0, 24.0, 0.0, 0.0), (4, 0, 0, 0.0, 12.0, 0.0, 0.0), (8, 0, 0, 0.0, 6.0, 0.0, 0.0), (16, 0, 0, 0.0, 3.0, 0.0, 0.0), (32, 0, 0, 0.0, 1.5, 0.0, 0.0), (64, 2, 368, 5.75, 6.5, 5.75, 0.0), (128, 4, 984, 7.6875, 8.0625, 1.9375, 1.336956521739), (256, 14, 1992, 7.78125, 7.96875, 0.09375, 1.012195121951), (471, 39, 3584, 7.609341825902, 7.711252653928, -0.171908174098, 0.977907383248)], [(7.711252653928, 48, 3584, 37, 18, 19, 0.0, 1.0, 1), (7.711252653928, 48, 3584, 39, 19, 20, 0.0, 1.0, 1), (7.711252653928, 48, 3584, 39, 19, 20, 0.0, 1.0, 1), (7.711252653928, 48, 3584, 39, 19, 20, 0.0, 1.0, 1), (7.711252653928, 48, 3584, 39, 19, 20, 0.0, 1.0, 1), (7.711252653928, 48, 3584, 39, 19, 20, 0.0, 1.0, 1), (8.11889596603, 48, 3776, 99, 45, 54, 0.407643312102, 1.052863436123, 1), (7.728237791932, 48, 3592, 23, 12, 11, 0.016985138004, 1.002202643172, 1), (7.779193205945, 48, 3616, 17, 9, 8, 0.067940552017, 1.008810572687, 1), (7.728237791932, 48, 3592, 39, 19, 20, 0.016985138004, 1.002202643172, 1), (7.711252653928, 48, 3584, 39, 19, 20, 0.0, 1.0, 1), (7.711252653928, 48, 3584, 39, 19, 20, 0.0, 1.0, 1), (8.033970276008, 48, 3736, 39, 19, 20, 0.322717622081, 1.041850220264, 1), (8.373673036093, 48, 3896, 39, 19, 20, 0.662420382166, 1.0859030837, 1), (6.779193205945, 48, 3145, 39, 19, 20, -0.932059447983, 0.879129955947, 1), (7.609341825902, 0, 3584, 39, 19, 20, -0.101910828025, 0.986784140969, 1), (7.898089171975, 48, 3672, 39, 19, 20, 0.186836518047, 1.02422907489, 1), (7.745222929936, 48, 3600, 42, 21, 21, 0.033970276008, 1.004405286344, 1), (6.866242038217, 48, 3186, 55, 26, 29, -0.845010615711, 0.890418502203, 1), (6.806682577566, 48, 2804, 44, 21, 23, -0.904570076362, 0.882694794613, 1), (6.866242038217, 48, 3186, 55, 26, 29, -0.845010615711, 0.890418502203, 1), (6.946921443737, 48, 3224, 54, 26, 28, -0.764331210191, 0.900881057269, 1), (7.354564755839, 48, 3416, 46, 21, 25, -0.356687898089, 0.953744493392, 1), (7.541401273885, 48, 3504, 44, 20, 24, -0.169851380042, 0.977973568282, 1), (7.187234042553, 48, 1641, 13, 7, 6, -0.524018611375, 0.932044943294, 1), (6.919491525424, 48, 1585, 22, 11, 11, -0.791761128504, 0.897323928545, 1), (7.427966101695, 48, 1705, 9, 5, 4, -0.283286552233, 0.963263225192, 1), (7.4, 48, 1691, 9, 5, 4, -0.311252653928, 0.959636563877, 1)], 0.589523980963135, [], [(7.710638297872, -0.000614356055, 0.999920329928), (7.739961759082, 0.028709105154, 1.003723014462)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (5.239074230984, 5.368579436694, 5.636419748502, 8.715111684238, 5.489254742014, 5.186094828648, 5.083079324106, 5.186094828648, 6.069084867578, 5.986672463944, 6.306020528024, 6.753402147749, 4.644527604771, 4.707808557561, 19.408121055678, 4.651885855096, 2182.720471583268, 4.673960606069, 272.406841960059, 6.042060008058, 14.556090791759, 5.097795824755, 0.637224478094, 4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.877847295861, 1.131403660785, -0.152866242038, 0.980176211454, 14.021223224026), (1.064683813907, 1.159370942287, 0.033970276008, 1.004405286344, 17.005428493308), (1.451095703504, 1.217212365395, 0.420382165605, 1.054515418502, 23.177307572961), (5.892709291614, 1.882070921114, 4.861995753715, 1.63050660793, 94.120005565457), (1.238781478451, 1.185431363687, 0.208067940552, 1.026982378855, 19.786165221504), (0.801414174841, 1.11996250017, -0.229299363057, 0.970264317181, 12.800411977501), (0.652794217304, 1.097715798975, -0.377919320594, 0.950991189427, 10.42661233148), (0.801414174841, 1.11996250017, -0.229299363057, 0.970264317181, 12.800411977501), (2.07529952516, 1.310648510414, 1.044585987261, 1.135462555066, 33.147266086247), (1.95640355913, 1.292851149458, 0.925690021231, 1.120044052863, 31.248226369431), (2.417125427495, 1.361815923163, 1.386411889597, 1.179790748899, 38.607005272094), (3.062560671657, 1.458430168354, 2.031847133758, 1.263491189427, 48.916078020526), (0.020097826646, 1.003008413887, -1.010615711253, 0.868942731278, 0.321008124136), (0.111392943419, 1.016674244621, -0.91932059448, 0.880781938326, 1.779199335263), (21.319460883971, 4.191278505176, 20.288747346072, 3.631057268722, 340.520408822375), (0.030713537899, 1.004597463972, -1.0, 0.87031938326, 0.490565241709), (3142.319460883971, 471.369143314255, 3141.288747346072, 408.364262114537, 50190.00777243923), (0.062560671657, 1.009364614228, -0.968152866242, 0.874449339207, 0.999236594428), (386.319460883971, 58.827587590506, 385.288747346072, 50.964482378855, 6170.402782330915), (2.03631089435, 1.304812360048, 1.005597356451, 1.130406485377, 32.5245287396), (14.319460883971, 3.143458878882, 13.288747346072, 2.723292951542, 228.714445494814), (0.67402563981, 1.100893899145, -0.356687898089, 0.953744493392, 10.765726566626), (-5.761218521549, 0.137611737393, -6.791932059448, 0.119218061674, -92.019798106057), (0.097631184921, 1.014614267385, -0.933082352978, 0.878997304997, 1.559392668698), (0.211022234441, 1.031587605547, -0.819691303458, 0.893701926231, 3.370506315031), (-4.72300196104, 0.293020835743, -5.753715498938, 0.253854625551, -75.437112007429), (-0.406371309217, 0.939170880949, -1.437084847115, 0.813637950718, -6.490676527949), (-5.850030641453, 0.124317582781, -6.880744179352, 0.107700851191, -93.438330194769), (2.340692306476, 1.350374762549, 1.309978768577, 1.169878854626, 37.386194025569), (-1.401805974009, 0.790165741168, -2.432519511907, 0.684549369464, -22.390038188911), (0.020097826646, 1.003008413887, -1.010615711253, 0.868942731278, 0.321008124136), (-6.660441289383, 0.003008413887, -7.691154827282, 0.002606298555, -106.382436363733), (0.359800586731, 1.053858016618, -0.670912951168, 0.912995594714, 5.746835886469), (1.319460883971, 1.197508144336, 0.288747346072, 1.037444933921, 21.074799315058), (0.0, 1.0, -1.030713537899, 0.866336432723, 0.0), (0.004246284501, 1.000635620034, -1.026467253398, 0.866887093516, 0.067822847029), (0.511115333778, 1.076508096862, -0.519598204121, 0.932618184433, 8.163677466366), (-0.68696923549, 0.897168593199, -1.717682773389, 0.777249838583, -10.972465307198), (0.293366919456, 1.043913659416, -0.737346618442, 0.904380435769, 4.685738719751), (-0.194147930854, 0.97093828395, -1.224861468752, 0.841159209311, -3.100985205304), (0.184701840492, 1.027647744783, -0.846011697407, 0.890288681311, 2.950109600651), (0.094970887194, 1.014216051361, -0.935742650705, 0.878652315947, 1.516901647258), (0.0, 1.0, -1.030713537899, 0.866336432723, 0.0), (0.167156380737, 1.025021390914, -0.863557157161, 0.888013375269, 2.669868596382), (-0.528159700629, 0.920940557123, -1.558873238527, 0.797844357008, -8.435914874227), (0.369726898004, 1.055343871442, -0.660986639895, 0.914282844881, 5.905381714205), (-0.201175666464, 0.969886312621, -1.231889204362, 0.840247848223, -3.213234169575), (0.047923549253, 1.007173605067, -0.982789988645, 0.872551188146, 0.765448370049), (-0.054750609422, 0.991804462414, -1.085464147321, 0.859236339926, -0.874492089886), (-0.187221477956, 0.971975094419, -1.217935015855, 0.842057435995, -2.990353956927), (0.234595678216, 1.035116279411, -0.796117859683, 0.896758944959, 3.747027970772), (0.223602416104, 1.033470714297, -0.807111121795, 0.895333331948, 3.57144050498), (0.202547144894, 1.030318981953, -0.828166393005, 0.892602871392, 3.235139807732), (0.309166334236, 1.0462786504, -0.721547203662, 0.906429313622, 4.938091403963), (0.258236513792, 1.038655041054, -0.772477024106, 0.899824703096, 4.124626027272), (0.325021341142, 1.048651962888, -0.705692196757, 0.908485400696, 5.191332021197), (-6.61793064872, 0.009371768688, -7.648644186618, 0.008119104654, -105.703444487869), (0.32299278514, 1.048348311346, -0.707720752759, 0.908222336303, 5.158931355778), (-6.660801648883, 0.002954472207, -7.691515186782, 0.002559566912, -106.388192126743), (-5.257581542286, 0.21300041045, -6.288295080185, 0.184530015758, -83.975567015498), (-0.488853417947, 0.926824256328, -1.519566955845, 0.802941619988, -7.808103902784), (-6.625404273702, 0.00825305284, -7.656117811601, 0.007149920357, -105.822815322258)], [(86.674731810364, 1.844986645807, -20.314807595297, 0.903061931875), (84.606549992182, 1.824824068076, -22.382989413479, 0.893192995187), (105.071742243639, 2.024337972477, -1.917797162022, 0.990848667846), (161.065836104842, 2.570220960155, 54.076296699181, 1.258040924522), (116.089876458517, 2.131753087342, 9.100337052856, 1.043424929774), (74.424731810364, 1.725562146938, -32.564807595297, 0.844607460723), (74.424731810364, 1.725562146938, -32.564807595297, 0.844607460723), (96.314328413336, 1.938962482021, -10.675210992325, 0.949060096899), (116.297198720966, 2.133774259366, 9.307659315305, 1.044414228811), (69.24632439307, 1.675078170549, -37.743215012591, 0.819897169541), (62.66816856454, 1.610948132728, -44.321370841121, 0.788507567899), (-78.854168893791, 0.231255542535, -185.843708299452, 0.113192188937), (-95.80186572915, 0.066033485264, -202.791405134811, 0.032321278263), (-102.263166278808, 0.003042662392, -209.252705684469, 0.001489285889)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.12398307977, 0.12398307977, 8.545295344152, 281.942307692308, 8.545295344152), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.139936719221, 0.263919798991, 7.836456276382, 176.4375, 7.836456276382), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.151211001461, 0.415130800452, 7.854206220793, 173.521739130435, 7.854206220793), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.105208431663, 0.520339232115, 7.855562897497, 214.75, 7.855562897497), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.042825436467, 0.563164668581, 7.674318214814, 25.5, 7.674318214814), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.105037432698, 0.668202101279, 7.842794974774, 174.5, 7.842794974774), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.039773575609, 0.707975676888, 6.788023570632, 180.0, 6.788023570632), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.073967350553, 0.781943027441, 8.284343261894, 105.75, 8.284343261894), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.076758700305, 0.858701727746, 7.641755052588, 217.5, 7.641755052588), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.858701727746, 0.0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.141298272254, 1.0, 6.252012441464, 120.0, 6.252012441464)], [('DT', 6, 0.012738853503, 6.294620748892, (6, 0, 50.429790975354, 0.013884854343), 0.055580874201, 0.012002961166, 7.710638297872, -0.000614356055, 0.999920329928, 6.68109215425, 0.000553038221, -0.000614356055, 7.70752688172, -0.003725772207, 0.999516839562, 6.667022364246, -0.013516751783, -0.003725772207), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (3, 0, 24.819308545336, 0.006833510062), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('KD', 3, 0.006369426752, 7.294620748892, (3, 1, 21.933463796477, 0.006038949283), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('KI_PID', 3, 0.006369426752, 7.294620748892, (3, 1, 22.016172506739, 0.006061721505), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('KP', 3, 0.006369426752, 7.294620748892, (3, 1, 21.933463796477, 0.006038949283), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('Q_START', 4, 0.008492569002, 6.879583249613, (4, 0, 33.485975212003, 0.009219706831), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.708779443255, -0.002473210673, 0.999679272515, 6.66652973132, -0.014009384709, -0.002473210673), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (5, 0, 42.577833919108, 0.011722971894), 0.04825286817, 0.010420442483, 7.710638297872, -0.000614356055, 0.999920329928, 6.680474081792, -6.5034237e-05, -0.000614356055, 7.708154506438, -0.00309814749, 0.999598230323, 6.666460508509, -0.01407860752, -0.00309814749), ('T_END', 3, 0.006369426752, 7.294620748892, (3, 0, 25.215515078529, 0.006942597764), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('_', 15, 0.031847133758, 4.972692654004, (13, 5, 102.925086666361, 0.028338404919), 0.109770952004, 0.023705573059, 7.710638297872, -0.000614356055, 0.999920329928, 6.684071421262, 0.003532305233, -0.000614356055, 7.771929824561, 0.060677170634, 1.00786865291, 6.690025040516, 0.009485924487, 0.060677170634), ('abs', 3, 0.006369426752, 7.294620748892, (3, 0, 25.828985507246, 0.00711150482), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('ap', 4, 0.008492569002, 6.879583249613, (4, 0, 33.207547169811, 0.009143047128), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.708779443255, -0.002473210673, 0.999679272515, 6.66652973132, -0.014009384709, -0.002473210673), ('args', 6, 0.012738853503, 6.294620748892, (6, 3, 36.105660377358, 0.009940985787), 0.055580874201, 0.012002961166, 7.710638297872, -0.000614356055, 0.999920329928, 6.68109215425, 0.000553038221, -0.000614356055, 7.741935483871, 0.030682829943, 1.00397896831, 6.667022364246, -0.013516751783, 0.030682829943), ('ax', 3, 0.006369426752, 7.294620748892, (3, 0, 26.526315789474, 0.007303501043), 0.032205387295, 0.006954910634, 7.676595744681, -0.034656909247, 0.995505670635, 6.678655458446, -0.001883657583, -0.034656909247, 7.675213675214, -0.036038978714, 0.995326443014, 6.667384165276, -0.013154950753, -0.036038978714), ('axes', 9, 0.019108280255, 5.70965824817, (9, 2, 68.708133971292, 0.018917437767), 0.075623570382, 0.016331279268, 7.710638297872, -0.000614356055, 0.999920329928, 6.682430857406, 0.001891741376, -0.000614356055, 7.722943722944, 0.011691069016, 1.00151610504, 6.671618171492, -0.008920944537, 0.011691069016), ('bench', 4, 0.008492569002, 6.879583249613, (4, 0, 34.413297394429, 0.009475026816), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.708779443255, -0.002473210673, 0.999679272515, 6.66652973132, -0.014009384709, -0.002473210673), ('c', 3, 0.006369426752, 7.294620748892, (3, 0, 26.0, 0.007158590308), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('col', 9, 0.019108280255, 5.70965824817, (9, 2, 68.708133971292, 0.018917437767), 0.075623570382, 0.016331279268, 7.710638297872, -0.000614356055, 0.999920329928, 6.682430857406, 0.001891741376, -0.000614356055, 7.722943722944, 0.011691069016, 1.00151610504, 6.671618171492, -0.008920944537, 0.011691069016), ('ctl', 5, 0.010615711253, 6.557655154725, (5, 0, 41.2100456621, 0.011346378211), 0.04825286817, 0.010420442483, 7.710638297872, -0.000614356055, 0.999920329928, 6.680474081792, -6.5034237e-05, -0.000614356055, 7.708154506438, -0.00309814749, 0.999598230323, 6.666460508509, -0.01407860752, -0.00309814749), ('default', 3, 0.006369426752, 7.294620748892, (3, 0, 25.299425758819, 0.006965700925), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('e', 7, 0.014861995754, 6.072228327555, (7, 2, 51.851059085842, 0.014276172656), 0.062553366486, 0.013508704919, 7.727659574468, 0.01640692054, 1.002127659574, 6.681606143442, 0.001067027413, 0.01640692054, 7.724137931034, 0.012885277107, 1.001670970682, 6.668113963956, -0.012425152073, 0.012885277107), ('err', 3, 0.006369426752, 7.294620748892, (3, 0, 24.657534246575, 0.00678896868), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('f', 6, 0.012738853503, 6.294620748892, (6, 0, 52.666666666667, 0.014500734214), 0.055580874201, 0.012002961166, 7.710638297872, -0.000614356055, 0.999920329928, 6.68109215425, 0.000553038221, -0.000614356055, 7.70752688172, -0.003725772207, 0.999516839562, 6.667022364246, -0.013516751783, -0.003725772207), ('fig', 4, 0.008492569002, 6.879583249613, (4, 0, 35.19298245614, 0.009689697813), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.69164882227, -0.019603831658, 0.99745776302, 6.66652973132, -0.014009384709, -0.019603831658), ('float', 7, 0.014861995754, 6.072228327555, (7, 4, 40.133333333333, 0.011049926579), 0.062553366486, 0.013508704919, 7.727659574468, 0.01640692054, 1.002127659574, 6.681606143442, 0.001067027413, 0.01640692054, 7.775862068966, 0.064609415038, 1.008378588789, 6.668113963956, -0.012425152073, 0.064609415038), ('gazebo', 3, 0.006369426752, 7.294620748892, (3, 0, 25.746630727763, 0.007088830046), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('inertia', 4, 0.008492569002, 6.879583249613, (4, 0, 33.514960719249, 0.009227687423), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.708779443255, -0.002473210673, 0.999679272515, 6.66652973132, -0.014009384709, -0.002473210673), ('join', 3, 0.006369426752, 7.294620748892, (3, 2, 15.009523809524, 0.004132578141), 0.032205387295, 0.006954910634, 7.744680851064, 0.033428197136, 1.004334989221, 6.678655458446, -0.001883657583, 0.033428197136, 7.74358974359, 0.032337089662, 1.004193493731, 6.667384165276, -0.013154950753, 0.032337089662), ('k', 4, 0.008492569002, 6.879583249613, (4, 1, 29.10502283105, 0.008013497476), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.72591006424, 0.014657410312, 1.001900782009, 6.66652973132, -0.014009384709, 0.014657410312), ('key', 3, 0.006369426752, 7.294620748892, (3, 0, 24.905660377358, 0.006857285346), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('ki', 8, 0.016985138004, 5.879583249613, (8, 0, 66.480466031771, 0.01830409307), 0.069221512566, 0.014948723624, 7.710638297872, -0.000614356055, 0.999920329928, 6.682046156411, 0.001507040382, -0.000614356055, 7.70626349892, -0.004989155008, 0.999353003302, 6.669663659895, -0.010875456134, -0.004989155008), ('label', 4, 0.008492569002, 6.879583249613, (4, 1, 30.785591766724, 0.008476209187), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.72591006424, 0.014657410312, 1.001900782009, 6.66652973132, -0.014009384709, 0.014657410312), ('len', 8, 0.016985138004, 5.879583249613, (8, 2, 59.415384615385, 0.016358861403), 0.069221512566, 0.014948723624, 7.710638297872, -0.000614356055, 0.999920329928, 6.682046156411, 0.001507040382, -0.000614356055, 7.758099352052, 0.046846698124, 1.006075108705, 6.669663659895, -0.010875456134, 0.046846698124), ('math', 6, 0.012738853503, 6.294620748892, (6, 3, 41.053740779768, 0.011303342726), 0.055580874201, 0.012002961166, 7.693617021277, -0.017635632651, 0.997713000281, 6.68109215425, 0.000553038221, -0.017635632651, 7.690322580645, -0.020930073283, 0.997285775188, 6.667022364246, -0.013516751783, -0.020930073283), ('max', 8, 0.016985138004, 5.879583249613, (8, 0, 75.612266153541, 0.020818355218), 0.069221512566, 0.014948723624, 7.710638297872, -0.000614356055, 0.999920329928, 6.682046156411, 0.001507040382, -0.000614356055, 7.68898488121, -0.022267772718, 0.9971123015, 6.669663659895, -0.010875456134, -0.022267772718), ('name', 6, 0.012738853503, 6.294620748892, (6, 1, 48.118925100057, 0.013248602726), 0.055580874201, 0.012002961166, 7.710638297872, -0.000614356055, 0.999920329928, 6.68109215425, 0.000553038221, -0.000614356055, 7.724731182796, 0.013478528868, 1.001747903936, 6.667022364246, -0.013516751783, 0.013478528868), ('open', 3, 0.006369426752, 7.294620748892, (3, 1, 20.142857142857, 0.005545940843), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.726495726496, 0.015243072568, 1.001976731052, 6.667384165276, -0.013154950753, 0.015243072568), ('os', 5, 0.010615711253, 6.557655154725, (5, 3, 27.882839173405, 0.007676993164), 0.04825286817, 0.010420442483, 7.710638297872, -0.000614356055, 0.999920329928, 6.680474081792, -6.5034237e-05, -0.000614356055, 7.742489270386, 0.031236616458, 1.004050783687, 6.666460508509, -0.01407860752, 0.031236616458), ('out', 3, 0.006369426752, 7.294620748892, (3, 0, 26.635220125786, 0.007333485717), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('out_dir', 4, 0.008492569002, 6.879583249613, (4, 3, 19.501886792453, 0.005369462223), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.743040685225, 0.031788031297, 1.004122291504, 6.66652973132, -0.014009384709, 0.031788031297), ('p', 12, 0.025477707006, 5.294620748892, (9, 4, 75.047619047619, 0.020662890707), 0.093501947624, 0.020192202127, 7.710638297872, -0.000614356055, 0.999920329928, 6.683359532279, 0.00282041625, -0.000614356055, 7.773420479303, 0.062167825375, 1.008061961936, 6.679539369755, -0.000999746274, 0.062167825375), ('path', 9, 0.019108280255, 5.70965824817, (9, 2, 65.041868823001, 0.017908003531), 0.075623570382, 0.016331279268, 7.710638297872, -0.000614356055, 0.999920329928, 6.682430857406, 0.001891741376, -0.000614356055, 7.74025974026, 0.029007086332, 1.003761656845, 6.671618171492, -0.008920944537, 0.029007086332), ('payload', 6, 0.012738853503, 6.294620748892, (6, 0, 50.905660377358, 0.014015875655), 0.055580874201, 0.012002961166, 7.710638297872, -0.000614356055, 0.999920329928, 6.68109215425, 0.000553038221, -0.000614356055, 7.690322580645, -0.020930073283, 0.997285775188, 6.667022364246, -0.013516751783, -0.020930073283), ('payload_kg', 5, 0.010615711253, 6.557655154725, (5, 0, 41.815645541673, 0.011513118266), 0.04825286817, 0.010420442483, 7.710638297872, -0.000614356055, 0.999920329928, 6.680474081792, -6.5034237e-05, -0.000614356055, 7.708154506438, -0.00309814749, 0.999598230323, 6.666460508509, -0.01407860752, -0.00309814749), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (3, 0, 24.819308545336, 0.006833510062), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('q', 6, 0.012738853503, 6.294620748892, (6, 1, 46.905697836014, 0.012914564382), 0.055580874201, 0.012002961166, 7.710638297872, -0.000614356055, 0.999920329928, 6.68109215425, 0.000553038221, -0.000614356055, 7.690322580645, -0.020930073283, 0.997285775188, 6.667022364246, -0.013516751783, -0.020930073283), ('qd', 6, 0.012738853503, 6.294620748892, (6, 0, 50.268016676593, 0.013840312962), 0.055580874201, 0.012002961166, 7.710638297872, -0.000614356055, 0.999920329928, 6.68109215425, 0.000553038221, -0.000614356055, 7.70752688172, -0.003725772207, 0.999516839562, 6.667022364246, -0.013516751783, -0.003725772207), ('qdes', 3, 0.006369426752, 7.294620748892, (3, 0, 25.053740779768, 0.006898056382), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('qq', 4, 0.008492569002, 6.879583249613, (4, 1, 29.126421404682, 0.008019389153), 0.040497356543, 0.00874560188, 7.744680851064, 0.033428197136, 1.004334989221, 6.679698490352, -0.000840625677, 0.033428197136, 7.72591006424, 0.014657410312, 1.001900782009, 6.66652973132, -0.014009384709, 0.014657410312), ('r', 18, 0.03821656051, 4.70965824817, (13, 11, 97.060606060606, 0.026723735149), 0.124757439597, 0.026941978229, 7.710638297872, -0.000614356055, 0.999920329928, 6.684648850409, 0.00410973438, -0.000614356055, 7.858719646799, 0.147466992871, 1.019123610584, 6.70263625353, 0.022097137501, 0.147466992871), ('rows', 18, 0.03821656051, 4.70965824817, (17, 6, 122.913029317318, 0.033841693094), 0.124757439597, 0.026941978229, 7.710638297872, -0.000614356055, 0.999920329928, 6.684648850409, 0.00410973438, -0.000614356055, 7.770419426049, 0.059166772121, 1.007672783499, 6.70263625353, 0.022097137501, 0.059166772121), ('run_step', 3, 0.006369426752, 7.294620748892, (3, 0, 24.822951667097, 0.006834513124), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('series', 3, 0.006369426752, 7.294620748892, (3, 0, 25.270440251572, 0.006957720334), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('sqrt', 3, 0.006369426752, 7.294620748892, (3, 2, 19.282051282051, 0.005308934824), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('ss', 3, 0.006369426752, 7.294620748892, (3, 0, 25.926421404682, 0.007138331885), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.709401709402, -0.001850944526, 0.999759968372, 6.667384165276, -0.013154950753, -0.001850944526), ('stats', 4, 0.008492569002, 6.879583249613, (4, 1, 30.733333333333, 0.008461820852), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.743040685225, 0.031788031297, 1.004122291504, 6.66652973132, -0.014009384709, 0.031788031297), ('sum', 7, 0.014861995754, 6.072228327555, (7, 3, 50.564102564103, 0.013921834406), 0.062553366486, 0.013508704919, 7.710638297872, -0.000614356055, 0.999920329928, 6.681606143442, 0.001067027413, -0.000614356055, 7.741379310345, 0.030126656417, 1.003906843384, 6.668113963956, -0.012425152073, 0.030126656417), ('t', 9, 0.019108280255, 5.70965824817, (9, 1, 72.645045127594, 0.020001389077), 0.075623570382, 0.016331279268, 7.710638297872, -0.000614356055, 0.999920329928, 6.682430857406, 0.001891741376, -0.000614356055, 7.722943722944, 0.011691069016, 1.00151610504, 6.671618171492, -0.008920944537, 0.011691069016), ('tau', 8, 0.016985138004, 5.879583249613, (7, 2, 63.590867579909, 0.017508498783), 0.069221512566, 0.014948723624, 7.710638297872, -0.000614356055, 0.999920329928, 6.682046156411, 0.001507040382, -0.000614356055, 7.70626349892, -0.004989155008, 0.999353003302, 6.669663659895, -0.010875456134, -0.004989155008), ('taus', 4, 0.008492569002, 6.879583249613, (4, 0, 34.666666666667, 0.009544787078), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.708779443255, -0.002473210673, 0.999679272515, 6.66652973132, -0.014009384709, -0.002473210673), ('tip', 3, 0.006369426752, 7.294620748892, (3, 1, 18.761904761905, 0.005165722677), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.726495726496, 0.015243072568, 1.001976731052, 6.667384165276, -0.013154950753, 0.015243072568), ('track', 4, 0.008492569002, 6.879583249613, (4, 0, 33.333333333333, 0.009177679883), 0.040497356543, 0.00874560188, 7.710638297872, -0.000614356055, 0.999920329928, 6.679698490352, -0.000840625677, -0.000614356055, 7.708779443255, -0.002473210673, 0.999679272515, 6.66652973132, -0.014009384709, -0.002473210673), ('w', 3, 0.006369426752, 7.294620748892, (3, 1, 21.333333333333, 0.005873715125), 0.032205387295, 0.006954910634, 7.710638297872, -0.000614356055, 0.999920329928, 6.678655458446, -0.001883657583, -0.000614356055, 7.726495726496, 0.015243072568, 1.001976731052, 6.667384165276, -0.013154950753, 0.015243072568), ('x', 18, 0.03821656051, 4.70965824817, (13, 9, 108.466666666667, 0.029864170338), 0.124757439597, 0.026941978229, 7.710638297872, -0.000614356055, 0.999920329928, 6.684648850409, 0.00410973438, -0.000614356055, 7.823399558499, 0.112146904571, 1.01454327975, 6.70263625353, 0.022097137501, 0.112146904571)], (63, (0.011140943559, -0.001850944526, -0.036038978714, 0.147466992871), (0.000196180925, -0.000614356055, -0.034656909247, 0.033428197136)), ((0, 6, 32, 0, 23, 2), ([], ['ax', 'fig', 'math', 'max', 'payload', 'q'], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'abs', 'ap', 'bench', 'c', 'ctl', 'default', 'err', 'f', 'gazebo', 'inertia', 'key', 'ki', 'out', 'payload_kg', 'plant_coeffs', 'qd', 'qdes', 'run_step', 'series', 'sqrt', 'ss', 'tau', 'taus', 'track'], [], ['_', 'args', 'axes', 'col', 'e', 'float', 'join', 'k', 'label', 'len', 'name', 'open', 'os', 'out_dir', 'p', 'path', 'qq', 'rows', 'stats', 'sum', 't', 'tip', 'w'], ['r', 'x']), [('r', 18, 4.70965824817, 97.060606060606, 0.147466992871, -0.000614356055), ('rows', 18, 4.70965824817, 122.913029317318, 0.059166772121, -0.000614356055), ('x', 18, 4.70965824817, 108.466666666667, 0.112146904571, -0.000614356055), ('_', 15, 4.972692654004, 102.925086666361, 0.060677170634, -0.000614356055), ('p', 12, 5.294620748892, 75.047619047619, 0.062167825375, -0.000614356055), ('axes', 9, 5.70965824817, 68.708133971292, 0.011691069016, -0.000614356055), ('col', 9, 5.70965824817, 68.708133971292, 0.011691069016, -0.000614356055), ('path', 9, 5.70965824817, 65.041868823001, 0.029007086332, -0.000614356055), ('t', 9, 5.70965824817, 72.645045127594, 0.011691069016, -0.000614356055), ('ki', 8, 5.879583249613, 66.480466031771, -0.004989155008, -0.000614356055)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 24.819308545336, -0.001850944526, -0.000614356055), ('KD', 3, 7.294620748892, 21.933463796477, -0.001850944526, -0.000614356055), ('KI_PID', 3, 7.294620748892, 22.016172506739, -0.001850944526, -0.000614356055), ('KP', 3, 7.294620748892, 21.933463796477, -0.001850944526, -0.000614356055), ('T_END', 3, 7.294620748892, 25.215515078529, -0.001850944526, -0.000614356055), ('abs', 3, 7.294620748892, 25.828985507246, -0.001850944526, -0.000614356055), ('ax', 3, 7.294620748892, 26.526315789474, -0.036038978714, -0.034656909247), ('c', 3, 7.294620748892, 26.0, -0.001850944526, -0.000614356055), ('default', 3, 7.294620748892, 25.299425758819, -0.001850944526, -0.000614356055), ('err', 3, 7.294620748892, 24.657534246575, -0.001850944526, -0.000614356055)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-lzo inventory")
 if any("identifier-lzo" in t for t in md_texts): p.append("md identifier-lzo anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lzo"]))
if __name__=="__main__": unittest.main()
