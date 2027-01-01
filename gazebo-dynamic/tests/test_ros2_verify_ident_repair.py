import ast,collections,math,os,unittest
# Distinct case-sensitively; Re-Pair grammar profile.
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
 base=Brep0/N if N else 0.0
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
 def expand(sym):
  if sym[0]=="T": return [sym[1]]
  a,b=rules0[sym[1]-1]; return expand(a)+expand(b)
 expanded=[]
 for sym in S0: expanded+=expand(sym)
 covered0=collections.Counter()
 for sym in S0:
  if sym[0]=="R": covered0.update(expand(sym))
 use=collections.Counter()
 for sym in S0:
  if sym[0]=="R": use[sym[1]]+=1
 for a,b in rules0:
  for sym in (a,b):
   if sym[0]=="R": use[sym[1]]+=1
 yl=[yields0[k] for k in range(1,Rcnt+1)]
 dl=[depths0[k] for k in range(1,Rcnt+1)]
 ul=[use.get(k,0) for k in range(1,Rcnt+1)]
 def distf(vals): return sorted(collections.Counter(vals).items())
 def stats(vals):
  if not vals: return (0.0,0.0,0.0,0,0)
  muv=sum(vals)/len(vals)
  return tuple(r12(v) for v in (muv,med7(sorted(vals)),
   math.sqrt(sum((v-muv)**2 for v in vals)/len(vals)),min(vals),max(vals)))
 gram_syms=list(S0)+[sym for pr in rules0 for sym in pr]
 gfreq=collections.Counter(gram_syms)
 Hgram=-sum((c/G0)*math.log2(c/G0) for c in gfreq.values()) if G0 else 0.0
 Bent=G0*Hgram
 Bdict=Brep0+8*sum(len(v) for v in freq)
 reps=[r[3] for r in rounds0]
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Rcnt,M0,G0,M0/N if N else 0.0,G0N,1-G0N,1-(M0/N if N else 0.0),
  sum(reps)/Rcnt if Rcnt else 0.0,sum(reps),
  A0,Brep0,base,base-Hbits,base/Hbits if Hbits else 0.0,
  Hbits/base if base else 0.0,
  Hgram,Bent,Bent/N if N else 0.0,(Bent/N-Hbits) if N else 0.0,
  (Bent/N)/Hbits if N and Hbits else 0.0,
  Hbits/(Bent/N) if N and Bent else 0.0,
  Bdict,Bdict/N if N else 0.0,
  sum(1 for sym in S0 if sym[0]=="T"),
  sum(1 for sym in S0 if sym[0]=="T")/M0 if M0 else 0.0,
  sum(1 for sym in S0 if sym[0]=="R"),
  sum(1 for sym in S0 if sym[0]=="R")/M0 if M0 else 0.0,
  len(set(S0)),len(gfreq),
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0,
  B0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  Bmtf0/N if N else 0.0,R0/(N+1) if N else 0.0,
  Bppm0/N if N else 0.0,sum(esc0.values())/N if N else 0.0,
  Bctw0/N if N else 0.0))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2,B0,Bmtf0,Bppm0,Bctw0)
 comp_rows=[tuple(r12(v) for v in (Brep0-Tx,Brep0/Tx if Tx else 0.0,Tx-Brep0)) for Tx in totals]
 dist=(distf(reps),distf(yl),distf(dl),distf(ul),
  tuple(r12(v) for v in (sum(1 for u in ul if u==0),sum(1 for u in ul if u==0)/Rcnt if Rcnt else 0.0,
   sum(1 for u in ul if u==1),sum(1 for u in ul if u==1)/Rcnt if Rcnt else 0.0,
   sum(1 for u in ul if u==2),sum(1 for u in ul if u==2)/Rcnt if Rcnt else 0.0,
   sum(1 for u in ul if u>=3),sum(1 for u in ul if u>=3)/Rcnt if Rcnt else 0.0,
   sum(1 for y in yl if y==2),sum(1 for y in yl if y==3),sum(1 for y in yl if y==4),
   sum(1 for y in yl if 5<=y<=8),sum(1 for y in yl if 9<=y<=16),
   sum(1 for y in yl if y>16))),
  stats(yl),stats(dl),stats(ul),
  sorted(gfreq.values(),reverse=True),
  sorted(collections.Counter(gfreq.values()).items()))
 maxr=max(reps) if reps else 0; minr=min(reps) if reps else 0
 cw_top=(rounds0[:10],rounds0[-10:])
 cw_bot=((sum(1 for r in rounds0 if r[3]==maxr),
   [r[0] for r in rounds0 if r[3]==maxr][:10]),
  (sum(1 for r in rounds0 if r[3]==minr),
   [r[0] for r in rounds0 if r[3]==minr][:10]),
  expanded==list(x),len(expanded))
 rule_rows=[(k,yields0[k],depths0[k],use.get(k,0)) for k in range(1,Rcnt+1)]
 max_ids=(sorted(rule_rows,key=lambda r:(-r[1],r[0]))[:10],
  sorted(rule_rows,key=lambda r:(-r[3],r[0]))[:10])
 min_ids=sorted(rule_rows,key=lambda r:(r[1],r[0]))[:10]
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  Rk,Mk,Gk,Bk=rep_stats(x[:k])
  row=[k,Rk,Mk,Gk,Gk/k if k else 0.0,Bk/k if k else 0.0]
  row+=[Bk/k-prev,(Bk/k)/prev if prev else 0.0] if prev is not None else [0.0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=Bk/k
 merges=pref
 def var_row(seq,**kw):
  R2,M2,G2,B2=rep_stats(seq,**kw)
  n=len(seq)
  return tuple(r12(v) for v in (R2,M2,G2,G2/n if n else 0.0,
   B2/n if n else 0.0,(B2/n-Hbits) if n else 0.0,
   (B2/n-base) if n else 0.0,(B2/n)/base if n and base else 0.0))
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(x,tie="max"),var_row(x,tie="first"),
  var_row(x,select="nonoverlap"),
  var_row(x,threshold=3),var_row(x,threshold=4),
  var_row(x,cap=1),var_row(x,cap=2),var_row(x,cap=4),
  var_row(x,cap=8),var_row(x,cap=16),
  var_row(list(reversed(x))),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<=2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 dd=[tuple(r12(v) for v in (N/2,Brep0/(N/2) if N else 0.0)),
  tuple(r12(v) for v in (2*N,Brep0/(2*N) if N else 0.0))]
 for A2 in (V,V+Rcnt+V1,2*A0):
  B2=G0*math.ceil(math.log2(A2)) if A2>1 else 0
  dd.append(tuple(r12(v) for v in (A2,B2,B2/N if N else 0.0,
   (B2/N-base) if N else 0.0)))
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
  R2,M2,G2,B2=rep_stats(seq2)
  n2=len(seq2)
  sens.append(tuple(r12(v) for v in (B2/n2 if n2 else 0.0,
   (B2/n2-base) if n2 else 0.0,(B2/n2)/base if n2 and base else 0.0,
   G2/n2 if n2 else 0.0)))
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
 ent_comps=[(Bctw0/N)*math.log(2),(Bppm0/N)*math.log(2),(sum(esc0.values())/N)*math.log(2),(Bmtf0/N)*math.log(2),(R0/(N+1))*math.log(2),(B0/N)*math.log(2),(c0*math.log2(N)/N)*math.log(2),Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
  ib=sum(1 for sym in S0 if sym[0]=="T" and sym[1] in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/N) if N else 0.0,r12(_cum_cov[0]+(ib/N if N else 0.0))))
  _cum_cov[0]+=ib/N if N else 0.0
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(1 for sym in S0 if sym[0]=="T" and sym[1] in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/N) if N else 0.0,r12(_cum_cov[0]+(ib_g/N if N else 0.0))))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   R2,M2,G2,B2=rep_stats(seq2)
   return Hb2,B2/N2 if N2 else 0.0,G2/N2 if N2 else 0.0,(G2/N2-G0N) if N2 else 0.0,(B2/N2-base) if N2 else 0.0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),(covered0.get(v,0),r12(covered0.get(v,0)/f)),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-G0N),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-G0N),r12(At),r12(Rt)))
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
  [(e[0],e[1],_dmap[e[0]][3],_dmap[e[0]][4][1],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(e[0],e[1],_dmap[e[0]][3],_dmap[e[0]][4][1],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 34, 258, 326, 0.724719101124, 0.915730337079, 0.084269662921, 0.275280898876, 2.882352941176, 98, 134, 2608, 7.325842696629, 1.261956924906, 1.208110273249, 0.827739008717, 6.754209692187, 2201.872359653056, 6.185034718127, 0.121148946403, 1.019978764601, 0.98041256809, 8048, 22.606741573034, 186, 0.720930232558, 72, 0.279069767442, 119, 134, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175, 7.921348314607, 4.880689194798, 6.002251612549, 0.885154061625, 6.66160138852, 2.002808988764, 6.282792294374), [(116, 1.046548956661, -116), (-240, 0.915730337079, 240), (432.0, 1.198529411765, -432.0), (449.256665266521, 1.208110273249, -449.256665266521), (447.256665266521, 1.206992037452, -447.256665266521), (-212, 0.924822695035, 212), (471.198425932584, 1.220515761337, -471.198425932584), (236.469905686912, 1.099711956536, -236.469905686912), (371.325943202782, 1.166017011765, -371.325943202782)], ([(1, 1), (2, 18), (3, 10), (5, 1), (6, 3), (8, 1)], [(2, 24), (3, 8), (4, 2)], [(1, 24), (2, 9), (3, 1)], [(1, 4), (2, 21), (3, 5), (4, 1), (5, 1), (6, 1), (7, 1)], (0, 0.0, 4, 0.117647058824, 21, 0.617647058824, 9, 0.264705882353, 24, 8, 2, 0, 0, 0), (2.352941176471, 2.0, 0.588235294118, 2, 4), (1.323529411765, 1.0, 0.526955084328, 1, 3), (2.441176470588, 2.0, 1.287751722294, 1, 7), [13, 10, 7, 7, 6, 6, 6, 6, 6, 5, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], [(1, 46), (2, 45), (3, 18), (4, 11), (5, 5), (6, 5), (7, 2), (10, 1), (13, 1)]), ([(1, "(('T', 'append'), ('T', 'warnings'))", 8, 8, 356, 348, 2), (2, "(('T', 'append'), ('T', 'errors'))", 6, 6, 348, 342, 2), (3, "(('T', 'list'), ('T', 'str'))", 6, 6, 342, 336, 2), (4, "(('T', 'read'), ('T', 'root'))", 6, 6, 336, 330, 2), (5, "(('R', 4), ('T', 'REQUIRED'))", 5, 5, 330, 325, 3), (6, "(('R', 2), ('T', 'sorted'))", 3, 3, 325, 322, 3), (7, "(('T', 'Path'), ('T', 'tmp'))", 3, 3, 322, 319, 2), (8, "(('T', '_'), ('T', 'check'))", 3, 3, 319, 316, 2), (9, "(('T', 'errors'), ('R', 8))", 3, 3, 316, 313, 3), (10, "(('T', 'errors'), ('T', 'print'))", 3, 3, 313, 310, 2)], [(25, "(('T', 'encoding'), ('T', 'errors'))", 2, 2, 278, 276, 2), (26, "(('T', 'errors'), ('R', 12))", 2, 2, 276, 274, 3), (27, "(('T', 'lower'), ('T', 'sdf'))", 2, 2, 274, 272, 2), (28, "(('T', 'ok'), ('T', 'bool'))", 2, 2, 272, 270, 2), (29, "(('T', 'parts'), ('T', 'path'))", 2, 2, 270, 268, 2), (30, "(('T', 'rel'), ('T', 'REQUIRED'))", 2, 2, 268, 266, 2), (31, "(('T', 's'), ('T', 's'))", 2, 2, 266, 264, 2), (32, "(('T', 'search'), ('T', 're'))", 2, 2, 264, 262, 2), (33, "(('T', 'self_test'), ('T', 'root'))", 2, 2, 262, 260, 2), (34, "(('T', 'sorted'), ('T', 'EXPECTED_PUBLISH'))", 2, 2, 260, 258, 2)]), ((1, [1]), (1, [17]), True, 356), ([(17, 4, 2, 1), (20, 4, 3, 2), (5, 3, 2, 5), (6, 3, 2, 2), (9, 3, 2, 3), (15, 3, 2, 3), (18, 3, 2, 2), (19, 3, 2, 2), (24, 3, 2, 2), (26, 3, 2, 2)], [(1, 2, 1, 7), (3, 2, 1, 6), (5, 3, 2, 5), (2, 2, 1, 4), (7, 2, 1, 3), (9, 3, 2, 3), (11, 2, 1, 3), (14, 2, 1, 3), (15, 3, 2, 3), (4, 2, 1, 2)]), [(1, 2, 1, 7), (2, 2, 1, 4), (3, 2, 1, 6), (4, 2, 1, 2), (7, 2, 1, 3), (8, 2, 1, 1), (10, 2, 1, 2), (11, 2, 1, 3), (12, 2, 1, 2), (13, 2, 1, 1)], [(1, 0, 1, 1, 1.0, 0.0, 0.0, 0.0), (2, 0, 2, 2, 1.0, 1.0, 1.0, 0.0), (4, 0, 4, 4, 1.0, 2.0, 1.0, 2.0), (8, 0, 8, 8, 1.0, 3.0, 1.0, 1.5), (16, 0, 16, 16, 1.0, 4.0, 1.0, 1.333333333333), (32, 2, 26, 30, 0.9375, 4.6875, 0.6875, 1.171875), (64, 5, 51, 61, 0.953125, 4.765625, 0.078125, 1.016666666667), (128, 12, 88, 112, 0.875, 5.25, 0.484375, 1.101639344262), (256, 23, 186, 232, 0.90625, 6.34375, 1.09375, 1.208333333333), (356, 34, 258, 326, 0.915730337079, 7.325842696629, 0.982092696629, 1.154812641833)], [(34, 257, 325, 0.912921348315, 7.303370786517, 1.239485014794, -0.022471910112, 0.996932515337), (34, 257, 325, 0.912921348315, 7.303370786517, 1.239485014794, -0.022471910112, 0.996932515337), (33, 259, 325, 0.912921348315, 7.303370786517, 1.239485014794, -0.022471910112, 0.996932515337), (16, 293, 325, 0.912921348315, 6.390449438202, 0.326563666479, -0.935393258427, 0.87231595092), (5, 325, 335, 0.941011235955, 6.587078651685, 0.523192879962, -0.738764044944, 0.899156441718), (1, 348, 350, 0.983146067416, 6.88202247191, 0.818136700187, -0.443820224719, 0.939417177914), (2, 342, 346, 0.97191011236, 6.803370786517, 0.739485014794, -0.522471910112, 0.928680981595), (4, 330, 338, 0.949438202247, 6.64606741573, 0.582181644007, -0.679775280899, 0.907208588957), (8, 316, 332, 0.932584269663, 6.52808988764, 0.464204115917, -0.797752808989, 0.891104294479), (16, 293, 325, 0.912921348315, 6.390449438202, 0.326563666479, -0.935393258427, 0.87231595092), (35, 256, 326, 0.915730337079, 7.325842696629, 1.261956924906, 0.0, 1.0), (39, 242, 320, 0.898876404494, 6.292134831461, 0.228249059737, -1.033707865169, 0.858895705521), (36, 222, 294, 0.907407407407, 6.351851851852, 0.287966080129, -0.973990844777, 0.867047261986), (40, 221, 301, 0.845505617978, 5.918539325843, -0.145346445881, -1.407303370787, 0.807898773006), (16, 229, 261, 0.733146067416, 5.13202247191, -0.931863299813, -2.193820224719, 0.700536809816), (34, 257, 325, 0.912921348315, 7.303370786517, 1.239485014794, -0.022471910112, 0.996932515337), (31, 264, 326, 0.915730337079, 7.325842696629, 1.261956924906, 0.0, 1.0)], 0.5979897507806657, [], [(7.327731092437, 0.001888395808, 1.00025777182, 0.915966386555), (7.323943661972, -0.001899034657, 0.999740775944, 0.915492957746)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.354899764889, 4.617470220467, 1.388241403762, 4.16044378225, 0.613542042176, 5.490660250503, 3.383035954564, 4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.218906522651, 1.036100040616, -1.043050402255, 0.857620420551, 2.93099965992), (0.597715616797, 1.098569735529, -0.664241308109, 0.909329023893, 8.002978843865), (-4.061076782959, 0.330284748783, -5.323033707865, 0.273389570552, -54.374874378416), (-0.061634159174, 0.989835864082, -1.32359108408, 0.819325756928, -0.825236714702), (-5.178731710099, 0.145971427389, -6.440688635005, 0.120826244608, -69.339463700301), (1.857462542883, 1.306315556197, 0.595505617978, 1.081288343558, 24.870077033685), (-1.183196576925, 0.804878155449, -2.445153501831, 0.666229046529, -15.842144503458), (0.048473778839, 1.007993847619, -1.213483146067, 0.834355828221, 0.649028761547), (-6.015411992885, 0.007993847619, -7.277368917791, 0.006616819504, -80.542006203878), (0.458586138389, 1.075625787763, -0.803370786517, 0.890337423313, 6.140135978523), (0.936114228277, 1.154375307108, -0.325842696629, 0.955521472393, 12.533890957192), (-0.0, 1.0, -1.261956924906, 0.827739008717, -0.0), (0.005617977528, 1.000926464933, -1.256338947378, 0.828505879882, 0.075220646808), (0.478011526451, 1.078829243235, -0.783945398455, 0.89298904837, 6.400227843829), (-0.552504742093, 0.908886024095, -1.814461666999, 0.752320416621, -7.397638003508), (0.209358937095, 1.034525541044, -1.052597987811, 0.856317145836, 2.803164410067), (-0.200160245632, 0.96699142214, -1.462117170538, 0.8004165212, -2.68000059922), (0.185427390534, 1.030578971556, -1.076529534372, 0.85305041632, 2.48273834883), (0.105689165948, 1.017429280486, -1.156267758958, 0.842165904069, 1.415101321329), (0.0, 1.0, -1.261956924906, 0.827739008717, 0.0), (0.132422115864, 1.021837831524, -1.129534809042, 0.845815033735, 1.773036142836), (-0.386176480156, 0.936315343875, -1.648133405062, 0.775024734585, -5.170623142241), (0.323094682086, 1.05328178898, -0.93886224282, 0.87184242391, 4.326003592074), (-0.179917979484, 0.970329589597, -1.44187490439, 0.803179652622, -2.408971328464), (0.068375938267, 1.011275927819, -1.193580986639, 0.837072534032, 0.915504249847), (-0.03606102124, 0.994053149647, -1.298017946146, 0.822816568701, -0.482830934911), (-0.165055669796, 0.972780544356, -1.427012594702, 0.805208403484, -2.209975774957), (0.194371837518, 1.03205400709, -1.067585087388, 0.854271360771, 2.602498010404), (0.20059945091, 1.033081007536, -1.061357473996, 0.855121449102, 2.685881239524), (0.182542676731, 1.030103251216, -1.079414248175, 0.852656644037, 2.444114122042), (0.286619376895, 1.047266618747, -0.975337548011, 0.866863432864, 3.837625695358), (0.23295597089, 1.038416945777, -1.029000954016, 0.859538213332, 3.119111587846), (0.300947414782, 1.049629466338, -0.961009510124, 0.868819253986, 4.029467736727), (-5.989199129604, 0.012316630776, -7.25115605451, 0.010194955749, -80.191034965426), (0.283846761709, 1.046809384674, -0.978110163197, 0.866484962386, 3.80050238779), (-6.032763373653, 0.005132418261, -7.294720298559, 0.004248302804, -80.774328614906), (-4.652313128904, 0.232783514723, -5.91427005381, 0.192683995722, -62.291100482196), (-0.529216437397, 0.912726516079, -1.791173362302, 0.755499341649, -7.085824484574), (-5.970677946048, 0.015370973198, -7.232634870954, 0.012723154118, -79.94304974302)], [(55.363120125424, 1.827578215845, -38.173863194599, 0.762059857377), (53.768917226873, 1.803747774434, -39.76806609315, 0.752123088255), (64.253372458864, 1.960471361098, -29.283610861159, 0.817473371524), (114.682513718101, 2.71429554325, 21.145530398078, 1.131801449937), (80.511444023072, 2.203500038451, -13.025539296952, 0.918810976446), (54.102250560206, 1.808730503093, -39.434732759817, 0.754200776344), (54.102250560206, 1.808730503093, -39.434732759817, 0.754200776344), (65.012362919757, 1.971816891662, -28.524620400266, 0.822204207845), (74.026225872756, 2.106557791445, -19.510757447267, 0.878388194927), (48.870747454563, 1.730529021736, -44.66623586546, 0.721592481272), (42.978793770083, 1.642455002298, -50.55818954994, 0.684867555297), (-50.046486925309, 0.251895805996, -143.583470245332, 0.105035002238), (-61.597760039762, 0.079225227222, -155.134743359785, 0.033035174546), (-66.616850563389, 0.004198928645, -160.153833883412, 0.001750860749)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.089887640449, 0.089887640449), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.095505617978, 0.185393258427), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.075842696629, 0.261235955056), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.092696629213, 0.35393258427), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.033707865169, 0.387640449438), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.0, 0.387640449438), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.01404494382, 0.401685393258), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.030898876404, 0.432584269663), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.011235955056, 0.443820224719), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.443820224719), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.078651685393, 0.522471910112)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, (4, 0.8), 0.059908607, 0.014253212128, 7.323943661972, -0.001899034657, 0.999740775944, 6.063201619417, -0.000684152306, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.316239316239, -0.00960338039, 0.998689109119, 6.042198655586, -0.021687116137, 0.91452991453, -0.001200422549, -0.001200422549, -0.00960338039), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, (0, 0.0), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.318181818182, -0.007660878447, 0.998954266592, 6.042903872357, -0.020981899366, 0.914772727273, -0.000957609806, -0.000957609806, -0.007660878447), ('Path', 8, 0.022471910112, 5.475733430966, (3, 0.375), 0.085291891892, 0.020292300035, 7.323943661972, -0.001899034657, 0.999740775944, 6.065282957646, 0.001397185922, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.333333333333, 0.007490636704, 1.001022494888, 6.044616580071, -0.019269191652, 0.916666666667, 0.000936329588, 0.000936329588, 0.007490636704), ('REQUIRED', 11, 0.030898876404, 5.016301812329, (7, 0.636363636364), 0.107436488872, 0.025560852487, 7.323943661972, -0.001899034657, 0.999740775944, 6.066651834577, 0.002766062854, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.373913043478, 0.048070346849, 1.0065617498, 6.052006120113, -0.01187965161, 0.921739130435, 0.006008793356, 0.006008793356, 0.048070346849), ('_', 3, 0.008426966292, 6.890770930245, (3, 1.0), 0.040249874513, 0.009576086447, 7.369014084507, 0.043171387878, 1.005893026873, 6.060793864566, -0.003091907158, 0.921126760563, 0.005396423485, 0.005396423485, 0.043171387878, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('append', 16, 0.044943820225, 4.475733430966, (14, 0.875), 0.139431101511, 0.033172880603, 7.346478873239, 0.02063617661, 1.002816901408, 6.0682354239, 0.004349652177, 0.918309859155, 0.002579522076, 0.002579522076, 0.02063617661, 7.505882352941, 0.180039656312, 1.024575965355, 6.072279857636, 0.008394085913, 0.938235294118, 0.022504957039, 0.022504957039, 0.180039656312), ('args', 4, 0.011235955056, 6.475733430966, (0, 0.0), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.318181818182, -0.007660878447, 0.998954266592, 6.042903872357, -0.020981899366, 0.914772727273, -0.000957609806, -0.000957609806, -0.007660878447), ('artifacts', 4, 0.011235955056, 6.475733430966, (0, 0.0), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.318181818182, -0.007660878447, 0.998954266592, 6.042903872357, -0.020981899366, 0.914772727273, -0.000957609806, -0.000957609806, -0.007660878447), ('base', 5, 0.01404494382, 6.153805336079, (2, 0.4), 0.059908607, 0.014253212128, 7.323943661972, -0.001899034657, 0.999740775944, 6.063201619417, -0.000684152306, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.316239316239, -0.00960338039, 0.998689109119, 6.042198655586, -0.021687116137, 0.91452991453, -0.001200422549, -0.001200422549, -0.00960338039), ('bool', 3, 0.008426966292, 6.890770930245, (2, 0.666666666667), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.297450424929, -0.0283922717, 0.99612436782, 6.044649361406, -0.019236410317, 0.912181303116, -0.003549033963, -0.003549033963, -0.0283922717), ('check', 5, 0.01404494382, 6.153805336079, (5, 1.0), 0.059908607, 0.014253212128, 7.323943661972, -0.001899034657, 0.999740775944, 6.063201619417, -0.000684152306, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.339031339031, 0.013188642402, 1.001800290144, 6.042198655586, -0.021687116137, 0.917378917379, 0.0016485803, 0.0016485803, 0.013188642402), ('documented', 3, 0.008426966292, 6.890770930245, (0, 0.0), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('dst', 3, 0.008426966292, 6.890770930245, (0, 0.0), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('errors', 23, 0.064606741573, 3.952171474909, (19, 0.826086956522), 0.176986066975, 0.04210780525, 7.323943661972, -0.001899034657, 0.999740775944, 6.069750320557, 0.005864548834, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.471471471471, 0.145628774842, 1.01987877448, 6.113384848449, 0.049499076726, 0.933933933934, 0.018203596855, 0.018203596855, 0.145628774842), ('failures', 5, 0.01404494382, 6.153805336079, (3, 0.6), 0.059908607, 0.014253212128, 7.323943661972, -0.001899034657, 0.999740775944, 6.063201619417, -0.000684152306, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.339031339031, 0.013188642402, 1.001800290144, 6.042198655586, -0.021687116137, 0.917378917379, 0.0016485803, 0.0016485803, 0.013188642402), ('findall', 3, 0.008426966292, 6.890770930245, (3, 1.0), 0.040249874513, 0.009576086447, 7.369014084507, 0.043171387878, 1.005893026873, 6.060793864566, -0.003091907158, 0.921126760563, 0.005396423485, 0.005396423485, 0.043171387878, 7.342776203966, 0.016933507337, 1.002311475695, 6.044649361406, -0.019236410317, 0.917847025496, 0.002116688417, 0.002116688417, 0.016933507337), ('list', 7, 0.019662921348, 5.668378508909, (6, 0.857142857143), 0.077256022676, 0.018380438714, 7.346478873239, 0.02063617661, 1.002816901408, 6.064700405264, 0.000814633541, 0.918309859155, 0.002579522076, 0.002579522076, 0.02063617661, 7.381088825215, 0.055246128586, 1.007541266019, 6.043168377395, -0.020717394328, 0.922636103152, 0.006905766073, 0.006905766073, 0.055246128586), ('main', 5, 0.01404494382, 6.153805336079, (0, 0.0), 0.059908607, 0.014253212128, 7.323943661972, -0.001899034657, 0.999740775944, 6.063201619417, -0.000684152306, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.316239316239, -0.00960338039, 0.998689109119, 6.042198655586, -0.021687116137, 0.91452991453, -0.001200422549, -0.001200422549, -0.00960338039), ('missing', 4, 0.011235955056, 6.475733430966, (0, 0.0), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.318181818182, -0.007660878447, 0.998954266592, 6.042903872357, -0.020981899366, 0.914772727273, -0.000957609806, -0.000957609806, -0.007660878447), ('name', 4, 0.011235955056, 6.475733430966, (0, 0.0), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.318181818182, -0.007660878447, 0.998954266592, 6.042903872357, -0.020981899366, 0.914772727273, -0.000957609806, -0.000957609806, -0.007660878447), ('needle', 3, 0.008426966292, 6.890770930245, (0, 0.0), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('ok', 9, 0.025280898876, 5.305808429524, (7, 0.777777777778), 0.092975717364, 0.022120404542, 7.323943661972, -0.001899034657, 0.999740775944, 6.065792280089, 0.001906508366, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.331412103746, 0.005569407117, 1.000760241156, 6.046606141692, -0.017279630031, 0.916426512968, 0.00069617589, 0.00069617589, 0.005569407117), ('parser', 4, 0.011235955056, 6.475733430966, (2, 0.5), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.318181818182, -0.007660878447, 0.998954266592, 6.042903872357, -0.020981899366, 0.914772727273, -0.000957609806, -0.000957609806, -0.007660878447), ('path', 8, 0.022471910112, 5.475733430966, (2, 0.25), 0.085291891892, 0.020292300035, 7.323943661972, -0.001899034657, 0.999740775944, 6.065282957646, 0.001397185922, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.310344827586, -0.015497869043, 0.997884493336, 6.044616580071, -0.019269191652, 0.913793103448, -0.00193723363, -0.00193723363, -0.015497869043), ('print', 7, 0.019662921348, 5.668378508909, (3, 0.428571428571), 0.077256022676, 0.018380438714, 7.346478873239, 0.02063617661, 1.002816901408, 6.064700405264, 0.000814633541, 0.918309859155, 0.002579522076, 0.002579522076, 0.02063617661, 7.335243553009, 0.009400856379, 1.001283245733, 6.043168377395, -0.020717394328, 0.916905444126, 0.001175107047, 0.001175107047, 0.009400856379), ('published', 3, 0.008426966292, 6.890770930245, (0, 0.0), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('rcl_hits', 4, 0.011235955056, 6.475733430966, (0, 0.0), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.295454545455, -0.030388151175, 0.995851924149, 6.042903872357, -0.020981899366, 0.911931818182, -0.003798518897, -0.003798518897, -0.030388151175), ('re', 5, 0.01404494382, 6.153805336079, (5, 1.0), 0.059908607, 0.014253212128, 7.346478873239, 0.02063617661, 1.002816901408, 6.063201619417, -0.000684152306, 0.918309859155, 0.002579522076, 0.002579522076, 0.02063617661, 7.339031339031, 0.013188642402, 1.001800290144, 6.042198655586, -0.021687116137, 0.917378917379, 0.0016485803, 0.0016485803, 0.013188642402), ('read', 6, 0.016853932584, 5.890770930245, (6, 1.0), 0.068817493173, 0.016372778094, 7.323943661972, -0.001899034657, 0.999740775944, 6.064019912531, 0.000134140808, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.382857142857, 0.057014446228, 1.007782646801, 6.042331135586, -0.021554636137, 0.922857142857, 0.007126805778, 0.007126805778, 0.057014446228), ('read_text', 3, 0.008426966292, 6.890770930245, (0, 0.0), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('rel', 16, 0.044943820225, 4.475733430966, (5, 0.3125), 0.139431101511, 0.033172880603, 7.323943661972, -0.001899034657, 0.999740775944, 6.0682354239, 0.004349652177, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.317647058824, -0.008195637806, 0.9988812703, 6.072279857636, 0.008394085913, 0.914705882353, -0.001024454726, -0.001024454726, -0.008195637806), ('replace', 3, 0.008426966292, 6.890770930245, (0, 0.0), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('root', 15, 0.042134831461, 4.568842835358, (13, 0.866666666667), 0.133435977377, 0.031746545051, 7.346478873239, 0.02063617661, 1.002816901408, 6.067964294208, 0.004078522485, 0.918309859155, 0.002579522076, 0.002579522076, 0.02063617661, 7.41348973607, 0.087647039441, 1.01196408974, 6.067544621821, 0.003658850097, 0.926686217009, 0.01095587993, 0.01095587993, 0.087647039441), ('s', 5, 0.01404494382, 6.153805336079, (4, 0.8), 0.059908607, 0.014253212128, 7.323943661972, -0.001899034657, 0.999740775944, 6.063201619417, -0.000684152306, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.316239316239, -0.00960338039, 0.998689109119, 6.042198655586, -0.021687116137, 0.91452991453, -0.001200422549, -0.001200422549, -0.00960338039), ('sdf', 4, 0.011235955056, 6.475733430966, (2, 0.5), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.318181818182, -0.007660878447, 0.998954266592, 6.042903872357, -0.020981899366, 0.914772727273, -0.000957609806, -0.000957609806, -0.007660878447), ('self_test', 3, 0.008426966292, 6.890770930245, (2, 0.666666666667), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('set', 3, 0.008426966292, 6.890770930245, (3, 1.0), 0.040249874513, 0.009576086447, 7.346478873239, 0.02063617661, 1.002816901408, 6.060793864566, -0.003091907158, 0.918309859155, 0.002579522076, 0.002579522076, 0.02063617661, 7.342776203966, 0.016933507337, 1.002311475695, 6.044649361406, -0.019236410317, 0.917847025496, 0.002116688417, 0.002116688417, 0.016933507337), ('shutil', 3, 0.008426966292, 6.890770930245, (2, 0.666666666667), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('sorted', 9, 0.025280898876, 5.305808429524, (7, 0.777777777778), 0.092975717364, 0.022120404542, 7.346478873239, 0.02063617661, 1.002816901408, 6.065792280089, 0.001906508366, 0.918309859155, 0.002579522076, 0.002579522076, 0.02063617661, 7.331412103746, 0.005569407117, 1.000760241156, 6.046606141692, -0.017279630031, 0.916426512968, 0.00069617589, 0.00069617589, 0.005569407117), ('str', 13, 0.036516853933, 4.775293712825, (10, 0.769230769231), 0.120870106332, 0.028756924118, 7.346478873239, 0.02063617661, 1.002816901408, 6.067360847171, 0.003475075448, 0.918309859155, 0.002579522076, 0.002579522076, 0.02063617661, 7.393586005831, 0.067743309202, 1.009247169508, 6.05905587301, -0.004829898713, 0.924198250729, 0.00846791365, 0.00846791365, 0.067743309202), ('subscribed', 3, 0.008426966292, 6.890770930245, (0, 0.0), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('target', 3, 0.008426966292, 6.890770930245, (0, 0.0), 0.040249874513, 0.009576086447, 7.323943661972, -0.001899034657, 0.999740775944, 6.060793864566, -0.003091907158, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.320113314448, -0.005729382182, 0.999217921757, 6.044649361406, -0.019236410317, 0.915014164306, -0.000716172773, -0.000716172773, -0.005729382182), ('tmp', 4, 0.011235955056, 6.475733430966, (3, 0.75), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.340909090909, 0.01506639428, 1.002056609035, 6.042903872357, -0.020981899366, 0.917613636364, 0.001883299285, 0.001883299285, 0.01506639428), ('warnings', 13, 0.036516853933, 4.775293712825, (11, 0.846153846154), 0.120870106332, 0.028756924118, 7.323943661972, -0.001899034657, 0.999740775944, 6.067360847171, 0.003475075448, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.416909620991, 0.091066924362, 1.012430914522, 6.05905587301, -0.004829898713, 0.927113702624, 0.011383365545, 0.011383365545, 0.091066924362), ('work', 4, 0.011235955056, 6.475733430966, (0, 0.0), 0.050434116514, 0.011999079885, 7.323943661972, -0.001899034657, 0.999740775944, 6.062174780046, -0.001710991677, 0.915492957746, -0.000237379332, -0.000237379332, -0.001899034657, 7.318181818182, -0.007660878447, 0.998954266592, 6.042903872357, -0.020981899366, 0.914772727273, -0.000957609806, -0.000957609806, -0.007660878447)], (45, (0.013417524143, -0.005729382182, -0.030388151175, 0.180039656312), (0.004110355014, -0.001899034657, -0.001899034657, 0.043171387878)), ((0, 3, 24, 4, 12, 2), ([], ['bool', 'path', 'rcl_hits'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', '_', 'args', 'artifacts', 'base', 'documented', 'dst', 'main', 'missing', 'name', 'needle', 'parser', 'published', 'read_text', 'rel', 'replace', 's', 'sdf', 'self_test', 'shutil', 'subscribed', 'target', 'work'], ['Path', 'ok', 'print', 'sorted'], ['REQUIRED', 'check', 'failures', 'findall', 'list', 're', 'read', 'root', 'set', 'str', 'tmp', 'warnings'], ['append', 'errors']), [('errors', 23, 3.952171474909, 0.826086956522, 0.145628774842, -0.001899034657), ('append', 16, 4.475733430966, 0.875, 0.180039656312, 0.02063617661), ('rel', 16, 4.475733430966, 0.3125, -0.008195637806, -0.001899034657), ('root', 15, 4.568842835358, 0.866666666667, 0.087647039441, 0.02063617661), ('str', 13, 4.775293712825, 0.769230769231, 0.067743309202, 0.02063617661), ('warnings', 13, 4.775293712825, 0.846153846154, 0.091066924362, -0.001899034657), ('REQUIRED', 11, 5.016301812329, 0.636363636364, 0.048070346849, -0.001899034657), ('ok', 9, 5.305808429524, 0.777777777778, 0.005569407117, -0.001899034657), ('sorted', 9, 5.305808429524, 0.777777777778, 0.005569407117, 0.02063617661), ('Path', 8, 5.475733430966, 0.375, 0.007490636704, -0.001899034657)], [('_', 3, 6.890770930245, 1.0, -0.005729382182, 0.043171387878), ('bool', 3, 6.890770930245, 0.666666666667, -0.0283922717, -0.001899034657), ('documented', 3, 6.890770930245, 0.0, -0.005729382182, -0.001899034657), ('dst', 3, 6.890770930245, 0.0, -0.005729382182, -0.001899034657), ('findall', 3, 6.890770930245, 1.0, 0.016933507337, 0.043171387878), ('needle', 3, 6.890770930245, 0.0, -0.005729382182, -0.001899034657), ('published', 3, 6.890770930245, 0.0, -0.005729382182, -0.001899034657), ('read_text', 3, 6.890770930245, 0.0, -0.005729382182, -0.001899034657), ('replace', 3, 6.890770930245, 0.0, -0.005729382182, -0.001899034657), ('self_test', 3, 6.890770930245, 0.666666666667, -0.005729382182, -0.001899034657)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-repair inventory")
 if any("identifier-repair" in t for t in md_texts): p.append("md identifier-repair anchor divergence")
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
  self.assertTrue(problems(src,["identifier-repair"]))
if __name__=="__main__": unittest.main()
