import ast,collections,math,os,unittest
# Distinct case-sensitively; Re-Pair grammar profile.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 88, 452, 628, 0.629526462396, 0.874651810585, 0.125348189415, 0.370473537604, 3.022727272727, 266, 261, 5652, 7.871866295265, 1.126782492759, 1.167052408206, 0.856859548868, 7.697448555446, 4833.997692820287, 6.732587315906, -0.0124964866, 0.998147319297, 1.0018561195, 14972, 20.852367688022, 328, 0.725663716814, 124, 0.274336283186, 208, 261, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394, 8.724233983287, 5.272490492333, 6.234759553587, 0.799721835883, 6.76430239993, 1.800835654596, 6.849922710953), [(-92, 0.983983286908, 92), (-92, 0.983983286908, 92), (782.0, 1.160574948665, -782.0), (809.029829800603, 1.167052408206, -809.029829800603), (807.029829800603, 1.16657064986, -807.029829800603), (-612, 0.902298850575, 612), (1175.442640524726, 1.262577366073, -1175.442640524726), (795.230876850457, 1.163736602809, -795.230876850457), (733.755493535626, 1.149190527753, -733.755493535626)], ([(1, 1), (2, 53), (3, 19), (4, 7), (5, 2), (6, 3), (7, 1), (18, 1), (21, 1)], [(2, 45), (3, 15), (4, 11), (5, 8), (6, 3), (7, 2), (8, 2), (13, 1), (16, 1)], [(1, 45), (2, 16), (3, 14), (4, 8), (5, 3), (6, 1), (7, 1)], [(1, 25), (2, 46), (3, 13), (4, 1), (5, 2), (6, 1)], (0, 0.0, 25, 0.284090909091, 46, 0.522727272727, 17, 0.193181818182, 45, 15, 11, 15, 2, 0), (3.363636363636, 2.0, 2.272272681809, 2, 16), (2.034090909091, 1.0, 1.343746996921, 1, 7), (2.0, 2.0, 0.929320377285, 1, 6), [15, 14, 11, 10, 9, 9, 8, 7, 7, 7, 6, 6, 6, 6, 6, 6, 6, 5, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], [(1, 88), (2, 92), (3, 44), (4, 15), (5, 5), (6, 7), (7, 3), (8, 1), (9, 2), (10, 1), (11, 1), (14, 1), (15, 1)]), ([(1, "(('T', 'checks'), ('T', 'Check'))", 21, 21, 718, 697, 2), (2, "(('T', 'append'), ('R', 1))", 18, 18, 697, 679, 3), (3, "(('T', 'list'), ('T', 'Check'))", 7, 7, 679, 672, 2), (4, "(('R', 3), ('T', 'checks'))", 6, 6, 672, 666, 3), (5, "(('T', 'g'), ('T', 'b'))", 6, 6, 666, 660, 2), (6, "(('T', 'r'), ('R', 5))", 6, 6, 660, 654, 3), (7, "(('T', 'add_argument'), ('T', 'parser'))", 5, 5, 654, 649, 2), (8, "(('T', 'root'), ('T', 'Path'))", 5, 5, 649, 644, 2), (9, "(('R', 2), ('T', 'WARN'))", 4, 4, 644, 640, 4), (10, "(('R', 2), ('T', 'rel'))", 4, 4, 640, 636, 4)], [(79, "(('T', 'proc'), ('T', 'run'))", 2, 2, 471, 469, 2), (80, "(('R', 79), ('T', 'subprocess'))", 2, 2, 469, 467, 3), (81, "(('T', 'rgb'), ('R', 6))", 2, 2, 467, 465, 4), (82, "(('T', 'robot_visual_colours'), ('T', 'world'))", 2, 2, 465, 463, 2), (83, "(('T', 'root'), ('T', 'checks'))", 2, 2, 463, 461, 2), (84, "(('T', 'status'), ('T', 'check'))", 2, 2, 461, 459, 2), (85, "(('T', 'str'), ('T', 'name'))", 2, 2, 459, 457, 2), (86, "(('T', 'text'), ('T', 'diffuse'))", 2, 2, 457, 455, 2), (87, "(('T', 'w'), ('T', 'w'))", 2, 1, 455, 454, 2), (88, "(('T', 'world'), ('R', 15))", 2, 2, 454, 452, 3)]), ((1, [1]), (1, [87]), True, 718), ([(64, 16, 7, 2), (49, 13, 6, 1), (18, 8, 4, 2), (71, 8, 5, 2), (46, 7, 5, 1), (51, 7, 4, 1), (44, 6, 4, 1), (48, 6, 5, 1), (68, 6, 3, 2), (21, 5, 4, 3)], [(2, 3, 2, 6), (4, 3, 2, 5), (8, 2, 1, 5), (14, 2, 1, 4), (6, 3, 2, 3), (10, 4, 3, 3), (13, 2, 1, 3), (15, 2, 1, 3), (17, 3, 2, 3), (19, 4, 3, 3)]), [(1, 2, 1, 2), (3, 2, 1, 2), (5, 2, 1, 1), (7, 2, 1, 2), (8, 2, 1, 5), (13, 2, 1, 3), (14, 2, 1, 4), (15, 2, 1, 3), (16, 2, 1, 1), (22, 2, 1, 3)], [(1, 0, 1, 1, 1.0, 0.0, 0.0, 0.0), (2, 0, 2, 2, 1.0, 1.0, 1.0, 0.0), (4, 0, 4, 4, 1.0, 2.0, 1.0, 2.0), (8, 0, 8, 8, 1.0, 3.0, 1.0, 1.5), (16, 0, 16, 16, 1.0, 4.0, 1.0, 1.333333333333), (32, 0, 32, 32, 1.0, 5.0, 1.0, 1.25), (64, 6, 44, 56, 0.875, 5.25, 0.25, 1.05), (128, 14, 89, 117, 0.9140625, 6.3984375, 1.1484375, 1.21875), (256, 27, 168, 222, 0.8671875, 6.0703125, -0.328125, 0.948717948718), (718, 88, 452, 628, 0.874651810585, 7.871866295265, 1.801553795265, 1.296781062798)], [(88, 453, 629, 0.876044568245, 7.884401114206, 1.1393173117, 0.012534818942, 1.001592356688), (87, 454, 628, 0.874651810585, 7.871866295265, 1.126782492759, 0.0, 1.0), (87, 453, 627, 0.873259052925, 7.859331476323, 1.114247673817, -0.012534818942, 0.998407643312), (35, 557, 627, 0.873259052925, 6.986072423398, 0.240988620892, -0.885793871866, 0.887473460722), (16, 613, 645, 0.898328690808, 7.186629526462, 0.441545723956, -0.685236768802, 0.912951167728), (1, 697, 699, 0.973537604457, 7.788300835655, 1.043217033148, -0.08356545961, 0.989384288747), (2, 679, 683, 0.951253481894, 7.610027855153, 0.864944052647, -0.261838440111, 0.966737438075), (4, 666, 674, 0.938718662953, 7.509749303621, 0.764665501115, -0.362116991643, 0.953998584572), (8, 644, 660, 0.91922005571, 7.353760445682, 0.608676643176, -0.518105849582, 0.934182590234), (16, 613, 645, 0.898328690808, 7.186629526462, 0.441545723956, -0.685236768802, 0.912951167728), (86, 457, 629, 0.876044568245, 7.884401114206, 1.1393173117, 0.012534818942, 1.001592356688), (95, 434, 624, 0.869080779944, 6.952646239554, 0.207562437048, -0.91922005571, 0.883227176221), (92, 403, 587, 0.8670605613, 6.936484490399, 0.191400687893, -0.935381804866, 0.881174073621), (93, 383, 569, 0.792479108635, 6.339832869081, -0.405250933425, -1.532033426184, 0.805378627035), (31, 397, 459, 0.639275766017, 5.114206128134, -1.630877674372, -2.757660167131, 0.649681528662), (66, 466, 598, 0.83286908078, 6.66295264624, -0.082131156267, -1.208913649025, 0.846426043878), (78, 474, 630, 0.877437325905, 7.019498607242, 0.274414804736, -0.852367688022, 0.891719745223)], 0.6107434329284556, [], [(7.873435326843, 0.001569031578, 1.000199321421, 0.874826147427), (7.870292887029, -0.001573408235, 0.999800122591, 0.874476987448)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.748004614151, 4.688657136966, 1.248244156635, 4.321606006038, 0.554324935775, 6.047178188061, 3.65461191929, 4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.104838908447, 1.015543010512, -1.021943584311, 0.870177725843, 1.804035150589), (0.019218597424, 1.002849274818, -1.107563895335, 0.859300977203, 0.330707614289), (-4.94424814791, 0.266984919287, -6.071030640669, 0.228768577495, -85.079075928864), (-0.510324248919, 0.924341303405, -1.637106741678, 0.792030672236, -8.781500083184), (-5.945361966623, 0.118563661965, -7.072144459381, 0.101592405903, -102.305929445858), (1.979150180781, 1.293421140305, 0.852367688022, 1.108280254777, 34.056597376985), (-1.472593310173, 0.781679019373, -2.599375802931, 0.669789131899, -25.339925161621), (0.037646002508, 1.005581250524, -1.089136490251, 0.861641896674, 0.647800638229), (-6.707437799998, 0.005581250524, -7.834220292757, 0.004782347806, -115.419492064818), (0.491684999722, 1.072895313701, -0.635097493036, 0.91932059448, 8.460761711998), (1.254916197494, 1.186049014992, 0.128133704735, 1.016277423921, 21.594205480175), (0.0, 1.0, -1.126782492759, 0.856859548868, 0.0), (0.00278551532, 1.000412969713, -1.123996977438, 0.857213405909, 0.047932276526), (0.435776669888, 1.06460656126, -0.69100582287, 0.912218297802, 7.498708656262), (-0.424755749412, 0.937027357725, -1.551538242171, 0.802900839017, -7.30906410325), (0.117028987895, 1.017350264477, -1.009753504863, 0.87172628866, 2.013798225568), (-0.149010983907, 0.977908208664, -1.275793476666, 0.83792998651, -2.564134411302), (0.152263316386, 1.022573969552, -0.974519176373, 0.876202270234, 2.620099531505), (0.121880812774, 1.018069577242, -1.004901679985, 0.872342638671, 2.097286910775), (0.0, 1.0, -1.126782492759, 0.856859548868, 0.0), (0.118854667432, 1.017620932654, -1.007927825327, 0.871958213272, 2.045213948088), (-0.288570643003, 0.957217634139, -1.415353135762, 0.820201070156, -4.965633380939), (0.228275469108, 1.03384323691, -0.898507023651, 0.885858449579, 3.928092884478), (-0.15750412887, 0.976649047887, -1.284286621629, 0.836851062574, -2.71028179379), (0.092653593457, 1.013736462907, -1.034128899302, 0.868629768277, 1.594354060915), (-0.014538473218, 0.99784458227, -1.141320965977, 0.855012658604, -0.250173500568), (-0.146929002471, 0.978216875168, -1.27371149523, 0.838194470351, -2.528308325846), (0.212411400053, 1.031491291476, -0.914371092706, 0.883843162675, 3.655108945308), (0.172801912976, 1.025618942334, -0.953980579783, 0.878811384238, 2.973521278643), (0.158849406816, 1.023550397811, -0.967933085943, 0.877038932111, 2.733430915973), (0.19707867481, 1.029218121017, -0.929703817948, 0.881895374861, 3.391268204292), (0.170808028319, 1.025323336718, -0.95597446444, 0.878558091743, 2.939211135014), (0.290845648221, 1.043119649323, -0.835936844537, 0.893807032134, 5.004780959279), (-6.686970240576, 0.008615691611, -7.813752733335, 0.007382437627, -115.067292703047), (0.232103237456, 1.03441072702, -0.894679255302, 0.886344708898, 3.99395992518), (-6.722930859202, 0.003284309573, -7.849713351961, 0.002814192019, -115.686091782503), (-5.324541704921, 0.210604069449, -6.451324197679, 0.180458107938, -91.623048529806), (-0.719959631908, 0.893261573468, -1.846742124666, 0.765399708862, -12.388840194979), (-6.658682846018, 0.012809471167, -7.785465338777, 0.010975917685, -114.580532063726)], [(82.884477207213, 1.772681749895, -44.090615794872, 0.811774574426), (82.131415982723, 1.765661416482, -44.843677019362, 0.808559711878), (83.17769237595, 1.775415217214, -43.797400626135, 0.813026327184), (200.55717355848, 2.869672983902, 73.582080556395, 1.31412621887), (144.275553475717, 2.344993548647, 17.300460473632, 1.07385668076), (66.731415982723, 1.622096549461, -60.243677019362, 0.742816208378), (66.731415982723, 1.622096549461, -60.243677019362, 0.742816208378), (106.674312918656, 1.994459970698, -20.300780083429, 0.913334778801), (98.764746985081, 1.920723880994, -28.210346017004, 0.879568377785), (89.051457875514, 1.830172773243, -37.923635126571, 0.838101776709), (76.208520857169, 1.710445854724, -50.766572144916, 0.783274525098), (-81.114733810244, 0.243816495264, -208.089826812329, 0.11165232095), (-100.81228135932, 0.060188196918, -227.787374361405, 0.027562334831), (-107.027636942068, 0.002246203559, -234.002729944153, 0.0010286172)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.057103064067, 0.057103064067), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.103064066852, 0.160167130919), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.071030640669, 0.231197771588), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.047353760446, 0.278551532033), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.025069637883, 0.303621169916), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.009749303621, 0.313370473538), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.023676880223, 0.33704735376), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.013927576602, 0.350974930362), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.004178272981, 0.355153203343), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.018105849582, 0.373259052925), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.08356545961, 0.456824512535)], [('Check', 33, 0.045961002786, 4.443445914465, (30, 0.909090909091), 0.14155814241, 0.030277641617, 7.870292887029, -0.001573408235, 0.999800122591, 6.748264499571, 0.003180697065, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 8.132846715328, 0.260980420064, 1.033153563625, 6.788085771794, 0.043001969288, 0.903649635036, 0.028997824452, 0.028997824452, 0.260980420064), ('FAIL', 19, 0.026462395543, 5.239912520379, (15, 0.789473684211), 0.096112230094, 0.020557289099, 7.870292887029, -0.001573408235, 0.999800122591, 6.747130562041, 0.002046759535, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 6.992846924177, -0.879019371087, 0.888334057247, 6.747305510425, 0.002221707919, 0.874105865522, -0.000545945063, -0.000545945063, -0.879019371087), ('Optional', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('PASS', 13, 0.018105849582, 5.787400315682, (6, 0.461538461538), 0.072631981547, 0.015535136798, 7.882845188285, 0.01097889302, 1.001394700139, 6.746341431773, 0.001257629266, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.889361702128, 0.017495406863, 1.002222523377, 6.736382627783, -0.008701174723, 0.876595744681, 0.001943934096, 0.001943934096, 0.017495406863), ('Path', 12, 0.016713091922, 5.902877533102, (9, 0.75), 0.068382667174, 0.014626257835, 7.870292887029, -0.001573408235, 0.999800122591, 6.746173559913, 0.001089757407, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.878186968839, 0.006320673574, 1.000802944732, 6.735083262681, -0.010000539825, 0.875354107649, 0.000702297064, 0.000702297064, 0.006320673574), ('WARN', 14, 0.019498607242, 5.680485111765, (10, 0.714285714286), 0.076774054808, 0.016421078134, 7.882845188285, 0.01097889302, 1.001394700139, 6.746496363775, 0.001412561269, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.913352272727, 0.041485977463, 1.005270157788, 6.737846384011, -0.007237418495, 0.879261363636, 0.004609553051, 0.004609553051, 0.041485977463), ('action', 4, 0.005571030641, 7.487840033823, (4, 1.0), 0.028914625114, 0.006184502296, 7.89539748954, 0.023531194275, 1.002989277687, 6.74377371374, -0.001310088766, 0.877266387727, 0.002614577142, 0.002614577142, 0.023531194275, 7.890756302521, 0.018890007256, 1.002399685989, 6.732862933377, -0.012220869129, 0.87675070028, 0.002098889695, 0.002098889695, 0.018890007256), ('add_argument', 5, 0.006963788301, 7.165911938936, (5, 1.0), 0.03458935694, 0.007398261487, 7.882845188285, 0.01097889302, 1.001394700139, 6.74428212096, -0.000801681546, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.88920056101, 0.017334265745, 1.002202052867, 6.732050926176, -0.01303287633, 0.876577840112, 0.001926029527, 0.001926029527, 0.017334265745), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, (2, 0.5), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.852941176471, -0.018925118794, 0.997595853628, 6.732862933377, -0.012220869129, 0.872549019608, -0.002102790977, -0.002102790977, -0.018925118794), ('append', 22, 0.030640668524, 5.028408415186, (21, 0.954545454545), 0.106795816915, 0.022842384166, 7.89539748954, 0.023531194275, 1.002989277687, 6.747433012532, 0.002349210026, 0.877266387727, 0.002614577142, 0.002614577142, 0.023531194275, 8.056034482759, 0.184168187494, 1.023395746394, 6.754449992292, 0.009366189786, 0.895114942529, 0.020463131944, 0.020463131944, 0.184168187494), ('arg', 3, 0.004178272981, 7.902877533102, (2, 0.666666666667), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('args', 7, 0.009749303621, 6.680485111765, (0, 0.0), 0.045144729721, 0.009655933062, 7.870292887029, -0.001573408235, 0.999800122591, 6.745024197634, -5.9604872e-05, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.860759493671, -0.011106801594, 0.998589051036, 6.731585511038, -0.013498291468, 0.873417721519, -0.001234089066, -0.001234089066, -0.011106801594), ('argv', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('attrib', 3, 0.004178272981, 7.902877533102, (3, 1.0), 0.022887983066, 0.004895473597, 7.882845188285, 0.01097889302, 1.001394700139, 6.74308999687, -0.001993805636, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.87972027972, 0.007853984456, 1.000997728386, 6.734185324556, -0.01089847795, 0.875524475524, 0.00087266494, 0.00087266494, 0.007853984456), ('b', 7, 0.009749303621, 6.680485111765, (6, 0.857142857143), 0.045144729721, 0.009655933062, 7.89539748954, 0.023531194275, 1.002989277687, 6.745024197634, -5.9604872e-05, 0.877266387727, 0.002614577142, 0.002614577142, 0.023531194275, 7.911392405063, 0.039526109799, 1.00502118663, 6.731585511038, -0.013498291468, 0.879043600563, 0.004391789978, 0.004391789978, 0.039526109799), ('base', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('bool', 4, 0.005571030641, 7.487840033823, (2, 0.5), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('c', 6, 0.008356545961, 6.902877533102, (5, 0.833333333333), 0.039983649859, 0.008552038056, 7.882845188285, 0.01097889302, 1.001394700139, 6.744687273059, -0.000396529447, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.875, 0.003133704735, 1.000398089172, 6.731647477201, -0.013436325305, 0.875, 0.000348189415, 0.000348189415, 0.003133704735), ('cand', 4, 0.005571030641, 7.487840033823, (2, 0.5), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('candidates', 4, 0.005571030641, 7.487840033823, (0, 0.0), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('check', 10, 0.013927576602, 6.165911938936, (9, 0.9), 0.059524853427, 0.012731674411, 7.89539748954, 0.023531194275, 1.002989277687, 6.745788837085, 0.000705034578, 0.877266387727, 0.002614577142, 0.002614577142, 0.023531194275, 7.868644067797, -0.003222227468, 0.999590665371, 6.733029712319, -0.012054090187, 0.874293785311, -0.000358025274, -0.000358025274, -0.003222227468), ('checks', 43, 0.059888579387, 4.061575279121, (39, 0.906976744186), 0.168602488154, 0.03606211289, 7.882845188285, 0.01097889302, 1.001394700139, 6.748804313737, 0.003720511231, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.205925925926, -0.665940369339, 0.91540247962, 6.826936892481, 0.081853089975, 0.900740740741, 0.026088930156, 0.026088930156, -0.665940369339), ('colour', 7, 0.009749303621, 6.680485111765, (4, 0.571428571429), 0.045144729721, 0.009655933062, 7.870292887029, -0.001573408235, 0.999800122591, 6.745024197634, -5.9604872e-05, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.886075949367, 0.014209654102, 1.001805118833, 6.731585511038, -0.013498291468, 0.876230661041, 0.001578850456, 0.001578850456, 0.014209654102), ('counts', 10, 0.013927576602, 6.165911938936, (7, 0.7), 0.059524853427, 0.012731674411, 7.870292887029, -0.001573408235, 0.999800122591, 6.745788837085, 0.000705034578, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.830508474576, -0.041357820688, 0.994746122566, 6.733029712319, -0.012054090187, 0.870056497175, -0.00459531341, -0.00459531341, -0.041357820688), ('detail', 10, 0.013927576602, 6.165911938936, (5, 0.5), 0.059524853427, 0.012731674411, 7.857740585774, -0.014125709491, 0.998205545043, 6.745788837085, 0.000705034578, 0.873082287308, -0.001569523277, -0.001569523277, -0.014125709491, 7.85593220339, -0.015934091875, 0.99797581777, 6.733029712319, -0.012054090187, 0.872881355932, -0.001770454653, -0.001770454653, -0.015934091875), ('diffuse', 4, 0.005571030641, 7.487840033823, (2, 0.5), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('exc', 4, 0.005571030641, 7.487840033823, (0, 0.0), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('expected', 5, 0.006963788301, 7.165911938936, (2, 0.4), 0.03458935694, 0.007398261487, 7.870292887029, -0.001573408235, 0.999800122591, 6.74428212096, -0.000801681546, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.863955119215, -0.00791117605, 0.998995006298, 6.732050926176, -0.01303287633, 0.873772791024, -0.000879019561, -0.000879019561, -0.00791117605), ('failed', 5, 0.006963788301, 7.165911938936, (3, 0.6), 0.03458935694, 0.007398261487, 7.857740585774, -0.014125709491, 0.998205545043, 6.74428212096, -0.000801681546, 0.873082287308, -0.001569523277, -0.001569523277, -0.014125709491, 7.851332398317, -0.020533896948, 0.997391483013, 6.732050926176, -0.01303287633, 0.87237026648, -0.002281544105, -0.002281544105, -0.020533896948), ('found', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('g', 6, 0.008356545961, 6.902877533102, (6, 1.0), 0.039983649859, 0.008552038056, 7.907949790795, 0.03608349553, 1.004583855235, 6.744687273059, -0.000396529447, 0.878661087866, 0.004009277281, 0.004009277281, 0.03608349553, 7.900280898876, 0.028414603612, 1.00360964002, 6.731647477201, -0.013436325305, 0.877808988764, 0.003157178179, 0.003157178179, 0.028414603612), ('get', 4, 0.005571030641, 7.487840033823, (3, 0.75), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.878151260504, 0.00628496524, 1.000798408535, 6.732862933377, -0.012220869129, 0.875350140056, 0.000698329471, 0.000698329471, 0.00628496524), ('group', 13, 0.018105849582, 5.787400315682, (6, 0.461538461538), 0.072631981547, 0.015535136798, 7.870292887029, -0.001573408235, 0.999800122591, 6.746341431773, 0.001257629266, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.863829787234, -0.008036508031, 0.99897908479, 6.736382627783, -0.008701174723, 0.873758865248, -0.000892945337, -0.000892945337, -0.008036508031), ('help', 5, 0.006963788301, 7.165911938936, (4, 0.8), 0.03458935694, 0.007398261487, 7.870292887029, -0.001573408235, 0.999800122591, 6.74428212096, -0.000801681546, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.88920056101, 0.017334265745, 1.002202052867, 6.732050926176, -0.01303287633, 0.876577840112, 0.001926029527, 0.001926029527, 0.017334265745), ('hint', 5, 0.006963788301, 7.165911938936, (2, 0.4), 0.03458935694, 0.007398261487, 7.857740585774, -0.014125709491, 0.998205545043, 6.74428212096, -0.000801681546, 0.873082287308, -0.001569523277, -0.001569523277, -0.014125709491, 7.851332398317, -0.020533896948, 0.997391483013, 6.732050926176, -0.01303287633, 0.87237026648, -0.002281544105, -0.002281544105, -0.020533896948), ('is_file', 10, 0.013927576602, 6.165911938936, (9, 0.9), 0.059524853427, 0.012731674411, 7.870292887029, -0.001573408235, 0.999800122591, 6.745788837085, 0.000705034578, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.005649717514, -0.86621657775, 0.889960455976, 6.733029712319, -0.012054090187, 0.875706214689, 0.001054404104, 0.001054404104, -0.86621657775), ('join', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('len', 4, 0.005571030641, 7.487840033823, (3, 0.75), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.878151260504, 0.00628496524, 1.000798408535, 6.732862933377, -0.012220869129, 0.875350140056, 0.000698329471, 0.000698329471, 0.00628496524), ('line', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('lines', 6, 0.008356545961, 6.902877533102, (3, 0.5), 0.039983649859, 0.008552038056, 7.870292887029, -0.001573408235, 0.999800122591, 6.744687273059, -0.000396529447, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.875, 0.003133704735, 1.000398089172, 6.731647477201, -0.013436325305, 0.875, 0.000348189415, 0.000348189415, 0.003133704735), ('link', 7, 0.009749303621, 6.680485111765, (4, 0.571428571429), 0.045144729721, 0.009655933062, 7.870292887029, -0.001573408235, 0.999800122591, 6.745024197634, -5.9604872e-05, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.873417721519, 0.001551426254, 1.000197084935, 6.731585511038, -0.013498291468, 0.87482419128, 0.000172380695, 0.000172380695, 0.001551426254), ('list', 12, 0.016713091922, 5.902877533102, (10, 0.833333333333), 0.068382667174, 0.014626257835, 7.870292887029, -0.001573408235, 0.999800122591, 6.746173559913, 0.001089757407, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.941926345609, 0.070060050344, 1.008900055935, 6.735083262681, -0.010000539825, 0.882436260623, 0.007784450038, 0.007784450038, 0.070060050344), ('m', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('matched', 6, 0.008356545961, 6.902877533102, (3, 0.5), 0.039983649859, 0.008552038056, 7.870292887029, -0.001573408235, 0.999800122591, 6.744687273059, -0.000396529447, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.887640449438, 0.015774154174, 1.002003864596, 6.731647477201, -0.013436325305, 0.876404494382, 0.001752683797, 0.001752683797, 0.015774154174), ('minimum', 3, 0.004178272981, 7.902877533102, (2, 0.666666666667), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('missing', 4, 0.005571030641, 7.487840033823, (0, 0.0), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.852941176471, -0.018925118794, 0.997595853628, 6.732862933377, -0.012220869129, 0.872549019608, -0.002102790977, -0.002102790977, -0.018925118794), ('model', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('name', 12, 0.016713091922, 5.902877533102, (8, 0.666666666667), 0.068382667174, 0.014626257835, 7.857740585774, -0.014125709491, 0.998205545043, 6.746173559913, 0.001089757407, 0.873082287308, -0.001569523277, -0.001569523277, -0.014125709491, 6.946175637394, -0.925690657871, 0.882405185359, 6.735083262681, -0.010000539825, 0.868271954674, -0.006379855911, -0.006379855911, -0.925690657871), ('ok', 5, 0.006963788301, 7.165911938936, (0, 0.0), 0.03458935694, 0.007398261487, 7.870292887029, -0.001573408235, 0.999800122591, 6.74428212096, -0.000801681546, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.851332398317, -0.020533896948, 0.997391483013, 6.732050926176, -0.01303287633, 0.87237026648, -0.002281544105, -0.002281544105, -0.020533896948), ('os', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('p', 4, 0.005571030641, 7.487840033823, (2, 0.5), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('parser', 7, 0.009749303621, 6.680485111765, (5, 0.714285714286), 0.045144729721, 0.009655933062, 7.870292887029, -0.001573408235, 0.999800122591, 6.745024197634, -5.9604872e-05, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.898734177215, 0.026867881951, 1.003413152732, 6.731585511038, -0.013498291468, 0.877637130802, 0.002985320217, 0.002985320217, 0.026867881951), ('path', 10, 0.013927576602, 6.165911938936, (7, 0.7), 0.059524853427, 0.012731674411, 7.870292887029, -0.001573408235, 0.999800122591, 6.745788837085, 0.000705034578, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.868644067797, -0.003222227468, 0.999590665371, 6.733029712319, -0.012054090187, 0.874293785311, -0.000358025274, -0.000358025274, -0.003222227468), ('plugin', 4, 0.005571030641, 7.487840033823, (2, 0.5), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('print', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('proc', 8, 0.011142061281, 6.487840033823, (6, 0.75), 0.050106161865, 0.01071712574, 7.870292887029, -0.001573408235, 0.999800122591, 6.745312630125, 0.000228827618, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.884507042254, 0.012640746989, 1.001605813223, 6.731817504412, -0.013266298094, 0.876056338028, 0.001404527443, 0.001404527443, 0.012640746989), ('r', 7, 0.009749303621, 6.680485111765, (6, 0.857142857143), 0.045144729721, 0.009655933062, 7.89539748954, 0.023531194275, 1.002989277687, 6.745024197634, -5.9604872e-05, 0.877266387727, 0.002614577142, 0.002614577142, 0.023531194275, 7.911392405063, 0.039526109799, 1.00502118663, 6.731585511038, -0.013498291468, 0.879043600563, 0.004391789978, 0.004391789978, 0.039526109799), ('readme', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('rel', 9, 0.012534818942, 6.317915032381, (6, 0.666666666667), 0.054893043072, 0.011740984002, 7.870292887029, -0.001573408235, 0.999800122591, 6.745564805114, 0.000481002608, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 6.96191819464, -0.909948100624, 0.884405036049, 6.732308038576, -0.01277576393, 0.87023977433, -0.004412036255, -0.004412036255, -0.909948100624), ('returncode', 4, 0.005571030641, 7.487840033823, (4, 1.0), 0.028914625114, 0.006184502296, 7.882845188285, 0.01097889302, 1.001394700139, 6.74377371374, -0.001310088766, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.890756302521, 0.018890007256, 1.002399685989, 6.732862933377, -0.012220869129, 0.87675070028, 0.002098889695, 0.002098889695, 0.018890007256), ('rgb', 8, 0.011142061281, 6.487840033823, (4, 0.5), 0.050106161865, 0.01071712574, 7.870292887029, -0.001573408235, 0.999800122591, 6.745312630125, 0.000228827618, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.859154929577, -0.012711365687, 0.998385215753, 6.731817504412, -0.013266298094, 0.87323943662, -0.001412373965, -0.001412373965, -0.012711365687), ('root', 23, 0.032033426184, 4.964278077766, (13, 0.565217391304), 0.110226229975, 0.023576109655, 7.882845188285, 0.01097889302, 1.001394700139, 6.74752450437, 0.002440701863, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.89928057554, 0.027414280275, 1.003482564267, 6.757046075386, 0.01196227288, 0.877697841727, 0.003046031142, 0.003046031142, 0.027414280275), ('run', 4, 0.005571030641, 7.487840033823, (4, 1.0), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('s', 6, 0.008356545961, 6.902877533102, (6, 1.0), 0.039983649859, 0.008552038056, 7.870292887029, -0.001573408235, 0.999800122591, 6.744687273059, -0.000396529447, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.862359550562, -0.009506744703, 0.998792313748, 6.731647477201, -0.013436325305, 0.873595505618, -0.001056304967, -0.001056304967, -0.009506744703), ('shutil', 3, 0.004178272981, 7.902877533102, (3, 1.0), 0.022887983066, 0.004895473597, 7.882845188285, 0.01097889302, 1.001394700139, 6.74308999687, -0.001993805636, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.87972027972, 0.007853984456, 1.000997728386, 6.734185324556, -0.01089847795, 0.875524475524, 0.00087266494, 0.00087266494, 0.007853984456), ('spec', 4, 0.005571030641, 7.487840033823, (0, 0.0), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('st_size', 3, 0.004178272981, 7.902877533102, (3, 1.0), 0.022887983066, 0.004895473597, 7.882845188285, 0.01097889302, 1.001394700139, 6.74308999687, -0.001993805636, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.87972027972, 0.007853984456, 1.000997728386, 6.734185324556, -0.01089847795, 0.875524475524, 0.00087266494, 0.00087266494, 0.007853984456), ('stat', 3, 0.004178272981, 7.902877533102, (3, 1.0), 0.022887983066, 0.004895473597, 7.882845188285, 0.01097889302, 1.001394700139, 6.74308999687, -0.001993805636, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.87972027972, 0.007853984456, 1.000997728386, 6.734185324556, -0.01089847795, 0.875524475524, 0.00087266494, 0.00087266494, 0.007853984456), ('status', 5, 0.006963788301, 7.165911938936, (4, 0.8), 0.03458935694, 0.007398261487, 7.857740585774, -0.014125709491, 0.998205545043, 6.74428212096, -0.000801681546, 0.873082287308, -0.001569523277, -0.001569523277, -0.014125709491, 7.851332398317, -0.020533896948, 0.997391483013, 6.732050926176, -0.01303287633, 0.87237026648, -0.002281544105, -0.002281544105, -0.020533896948), ('str', 21, 0.029247910864, 5.095522611044, (10, 0.47619047619), 0.103302074872, 0.022095113344, 7.870292887029, -0.001573408235, 0.999800122591, 6.747337160717, 0.002253358211, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 6.989956958393, -0.881909336872, 0.887966931374, 6.751958449588, 0.006874647082, 0.873744619799, -0.000907190786, -0.000907190786, -0.881909336872), ('strict', 4, 0.005571030641, 7.487840033823, (2, 0.5), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('subprocess', 4, 0.005571030641, 7.487840033823, (4, 1.0), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.865546218487, -0.006320076777, 0.999197131082, 6.732862933377, -0.012220869129, 0.873949579832, -0.000702230753, -0.000702230753, -0.006320076777), ('tail', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('text', 5, 0.006963788301, 7.165911938936, (2, 0.4), 0.03458935694, 0.007398261487, 7.870292887029, -0.001573408235, 0.999800122591, 6.74428212096, -0.000801681546, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.863955119215, -0.00791117605, 0.998995006298, 6.732050926176, -0.01303287633, 0.873772791024, -0.000879019561, -0.000879019561, -0.00791117605), ('tool', 4, 0.005571030641, 7.487840033823, (2, 0.5), 0.028914625114, 0.006184502296, 7.870292887029, -0.001573408235, 0.999800122591, 6.74377371374, -0.001310088766, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.852941176471, -0.018925118794, 0.997595853628, 6.732862933377, -0.012220869129, 0.872549019608, -0.002102790977, -0.002102790977, -0.018925118794), ('tuple', 3, 0.004178272981, 7.902877533102, (3, 1.0), 0.022887983066, 0.004895473597, 7.89539748954, 0.023531194275, 1.002989277687, 6.74308999687, -0.001993805636, 0.877266387727, 0.002614577142, 0.002614577142, 0.023531194275, 7.87972027972, 0.007853984456, 1.000997728386, 6.734185324556, -0.01089847795, 0.875524475524, 0.00087266494, 0.00087266494, 0.007853984456), ('validator', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.854545454545, -0.017320840719, 0.997799652577, 6.734185324556, -0.01089847795, 0.872727272727, -0.001924537858, -0.001924537858, -0.017320840719), ('visual', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('visuals', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132), ('w', 3, 0.004178272981, 7.902877533102, (2, 0.666666666667), 0.022887983066, 0.004895473597, 7.857740585774, -0.014125709491, 0.998205545043, 6.74308999687, -0.001993805636, 0.873082287308, -0.001569523277, -0.001569523277, -0.014125709491, 7.854545454545, -0.017320840719, 0.997799652577, 6.734185324556, -0.01089847795, 0.872727272727, -0.001924537858, -0.001924537858, -0.017320840719), ('which', 3, 0.004178272981, 7.902877533102, (3, 1.0), 0.022887983066, 0.004895473597, 7.882845188285, 0.01097889302, 1.001394700139, 6.74308999687, -0.001993805636, 0.875871687587, 0.001219877002, 0.001219877002, 0.01097889302, 7.87972027972, 0.007853984456, 1.000997728386, 6.734185324556, -0.01089847795, 0.875524475524, 0.00087266494, 0.00087266494, 0.007853984456), ('world', 8, 0.011142061281, 6.487840033823, (4, 0.5), 0.050106161865, 0.01071712574, 7.870292887029, -0.001573408235, 0.999800122591, 6.745312630125, 0.000228827618, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.859154929577, -0.012711365687, 0.998385215753, 6.731817504412, -0.013266298094, 0.87323943662, -0.001412373965, -0.001412373965, -0.012711365687), ('wrong', 3, 0.004178272981, 7.902877533102, (0, 0.0), 0.022887983066, 0.004895473597, 7.870292887029, -0.001573408235, 0.999800122591, 6.74308999687, -0.001993805636, 0.874476987448, -0.000174823137, -0.000174823137, -0.001573408235, 7.867132867133, -0.004733428132, 0.999398690481, 6.734185324556, -0.01089847795, 0.874125874126, -0.000525936459, -0.000525936459, -0.004733428132)], (83, (-0.056157255323, -0.004733428132, -0.925690657871, 0.260980420064), (0.001602475215, -0.001573408235, -0.014125709491, 0.03608349553)), ((6, 14, 34, 12, 15, 2), (['FAIL', 'checks', 'is_file', 'name', 'rel', 'str'], ['allow_unbuilt', 'args', 'counts', 'detail', 'failed', 'hint', 'missing', 'ok', 'rgb', 'status', 'tool', 'validator', 'w', 'world'], ['Optional', 'arg', 'argv', 'base', 'bool', 'cand', 'candidates', 'check', 'diffuse', 'exc', 'expected', 'found', 'group', 'join', 'line', 'm', 'minimum', 'model', 'os', 'p', 'path', 'plugin', 'print', 'readme', 'run', 's', 'spec', 'strict', 'subprocess', 'tail', 'text', 'visual', 'visuals', 'wrong'], ['Path', 'attrib', 'c', 'get', 'len', 'lines', 'link', 'shutil', 'st_size', 'stat', 'tuple', 'which'], ['PASS', 'WARN', 'action', 'add_argument', 'b', 'colour', 'g', 'help', 'list', 'matched', 'parser', 'proc', 'r', 'returncode', 'root'], ['Check', 'append']), [('checks', 43, 4.061575279121, 0.906976744186, -0.665940369339, 0.01097889302), ('Check', 33, 4.443445914465, 0.909090909091, 0.260980420064, -0.001573408235), ('root', 23, 4.964278077766, 0.565217391304, 0.027414280275, 0.01097889302), ('append', 22, 5.028408415186, 0.954545454545, 0.184168187494, 0.023531194275), ('str', 21, 5.095522611044, 0.47619047619, -0.881909336872, -0.001573408235), ('FAIL', 19, 5.239912520379, 0.789473684211, -0.879019371087, -0.001573408235), ('WARN', 14, 5.680485111765, 0.714285714286, 0.041485977463, 0.01097889302), ('PASS', 13, 5.787400315682, 0.461538461538, 0.017495406863, 0.01097889302), ('group', 13, 5.787400315682, 0.461538461538, -0.008036508031, -0.001573408235), ('Path', 12, 5.902877533102, 0.75, 0.006320673574, -0.001573408235)], [('Optional', 3, 7.902877533102, 0.0, -0.004733428132, -0.001573408235), ('arg', 3, 7.902877533102, 0.666666666667, -0.004733428132, -0.001573408235), ('argv', 3, 7.902877533102, 0.0, -0.004733428132, -0.001573408235), ('attrib', 3, 7.902877533102, 1.0, 0.007853984456, 0.01097889302), ('base', 3, 7.902877533102, 0.0, -0.004733428132, -0.001573408235), ('found', 3, 7.902877533102, 0.0, -0.004733428132, -0.001573408235), ('join', 3, 7.902877533102, 0.0, -0.004733428132, -0.001573408235), ('line', 3, 7.902877533102, 0.0, -0.004733428132, -0.001573408235), ('m', 3, 7.902877533102, 0.0, -0.004733428132, -0.001573408235), ('minimum', 3, 7.902877533102, 0.666666666667, -0.004733428132, -0.001573408235)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-repair inventory")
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
