import ast,collections,math,os,unittest
# Distinct case-sensitively; Re-Pair grammar profile.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 60, 313, 433, 0.664543524416, 0.91932059448, 0.08067940552, 0.335456475584, 2.633333333333, 158, 207, 3464, 7.354564755839, 0.67402563981, 1.100893899145, 0.908352749322, 7.39586752054, 3202.410636393803, 6.799173325677, 0.118634209648, 1.017758179031, 0.98255167151, 10096, 21.435244161359, 237, 0.757188498403, 76, 0.242811501597, 163, 207, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807, 9.021231422505, 5.27873314202, 6.274167806813, 0.830508474576, 6.89156135047, 1.957537154989, 6.77817030095), [(-304, 0.91932059448, 304), (-304, 0.91932059448, 304), (308.0, 1.097591888466, -308.0), (317.466076350301, 1.100893899145, -317.466076350301), (315.466076350301, 1.10019459342, -315.466076350301), (-785, 0.815250647211, 785), (508.866962991302, 1.17219764952, -508.866962991302), (218.074603928555, 1.06718410848, -218.074603928555), (271.481788252584, 1.085036880057, -271.481788252584)], ([(2, 40), (3, 11), (4, 6), (6, 1), (7, 1), (8, 1)], [(2, 33), (3, 10), (4, 6), (5, 3), (6, 3), (8, 2), (9, 1), (10, 1), (11, 1)], [(1, 33), (2, 13), (3, 6), (4, 4), (5, 2), (6, 1), (7, 1)], [(1, 21), (2, 31), (3, 6), (4, 1), (6, 1)], (0, 0.0, 21, 0.35, 31, 0.516666666667, 8, 0.133333333333, 33, 10, 6, 8, 3, 0), (3.316666666667, 2.0, 2.125179730961, 2, 11), (1.933333333333, 1.0, 1.376791761871, 1, 7), (1.85, 2.0, 0.872257607209, 1, 6), [11, 8, 7, 7, 6, 6, 6, 6, 6, 5, 5, 5, 5, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1], [(1, 94), (2, 62), (3, 24), (4, 10), (5, 8), (6, 5), (7, 2), (8, 1), (11, 1)]), ([(1, "(('T', 'axes'), ('T', 'col'))", 8, 8, 471, 463, 2), (2, "(('T', 'float'), ('T', 'x'))", 7, 7, 463, 456, 2), (3, "(('T', '_'), ('T', '_'))", 6, 4, 456, 452, 2), (4, "(('T', 'x'), ('T', 'r'))", 6, 6, 452, 446, 2), (5, "(('R', 2), ('R', 4))", 4, 4, 446, 442, 4), (6, "(('T', 'os'), ('T', 'out_dir'))", 4, 4, 442, 438, 2), (7, "(('R', 6), ('T', 'args'))", 4, 4, 438, 434, 3), (8, "(('T', 'r'), ('T', 'r'))", 4, 4, 434, 430, 2), (9, "(('R', 8), ('T', 'rows'))", 4, 4, 430, 426, 3), (10, "(('T', 'KP'), ('T', 'KD'))", 3, 3, 426, 423, 2)], [(51, "(('T', 'parse_gazebo_log'), ('T', 'path'))", 2, 2, 333, 331, 2), (52, "(('T', 'plant_coeffs'), ('T', 'payload_kg'))", 2, 2, 331, 329, 2), (53, "(('T', 'plot'), ('R', 28))", 2, 2, 329, 327, 11), (54, "(('T', 'q'), ('T', 'qd'))", 2, 2, 327, 325, 2), (55, "(('T', 'qq'), ('R', 13))", 2, 2, 325, 323, 4), (56, "(('T', 'set_title'), ('R', 1))", 2, 2, 323, 321, 3), (57, "(('T', 'tau'), ('R', 31))", 2, 2, 321, 319, 6), (58, "(('T', 'track'), ('T', 'max'))", 2, 2, 319, 317, 2), (59, "(('T', 'w'), ('R', 40))", 2, 2, 317, 315, 3), (60, "(('T', 'writerow'), ('R', 59))", 2, 2, 315, 313, 4)]), ((1, [1]), (40, [21, 22, 23, 24, 25, 26, 27, 28, 29, 30]), True, 471), ([(53, 11, 7, 2), (28, 10, 6, 1), (27, 9, 5, 1), (26, 8, 4, 1), (50, 8, 4, 2), (44, 6, 4, 2), (48, 6, 3, 1), (57, 6, 5, 2), (15, 5, 3, 2), (22, 5, 3, 1)], [(1, 2, 1, 6), (5, 4, 2, 4), (2, 2, 1, 3), (3, 2, 1, 3), (4, 2, 1, 3), (11, 2, 1, 3), (18, 2, 1, 3), (19, 3, 2, 3), (7, 3, 2, 2), (9, 3, 2, 2)]), [(1, 2, 1, 6), (2, 2, 1, 3), (3, 2, 1, 3), (4, 2, 1, 3), (6, 2, 1, 1), (8, 2, 1, 1), (10, 2, 1, 2), (11, 2, 1, 3), (12, 2, 1, 1), (14, 2, 1, 1)], [(1, 0, 1, 1, 1.0, 0.0, 0.0, 0.0), (2, 0, 2, 2, 1.0, 1.0, 1.0, 0.0), (4, 0, 4, 4, 1.0, 2.0, 1.0, 2.0), (8, 0, 8, 8, 1.0, 3.0, 1.0, 1.5), (16, 0, 16, 16, 1.0, 4.0, 1.0, 1.333333333333), (32, 0, 32, 32, 1.0, 5.0, 1.0, 1.25), (64, 8, 48, 64, 1.0, 6.0, 1.0, 1.2), (128, 14, 100, 128, 1.0, 7.0, 1.0, 1.166666666667), (256, 32, 185, 249, 0.97265625, 6.80859375, -0.19140625, 0.97265625), (471, 60, 313, 433, 0.91932059448, 7.354564755839, 0.545971005839, 1.080188512619)], [(60, 313, 433, 0.91932059448, 7.354564755839, 0.67402563981, 0.0, 1.0), (60, 313, 433, 0.91932059448, 7.354564755839, 0.67402563981, 0.0, 1.0), (60, 313, 433, 0.91932059448, 7.354564755839, 0.67402563981, 0.0, 1.0), (21, 391, 433, 0.91932059448, 7.354564755839, 0.67402563981, 0.0, 1.0), (9, 426, 444, 0.942675159236, 7.541401273885, 0.860862157856, 0.186836518047, 1.025404157044), (1, 463, 465, 0.987261146497, 7.898089171975, 1.217550055945, 0.543524416136, 1.073903002309), (2, 456, 460, 0.976645435244, 7.813163481953, 1.132624365924, 0.458598726115, 1.062355658199), (4, 446, 454, 0.963906581741, 7.711252653928, 1.030713537899, 0.356687898089, 1.048498845266), (8, 430, 446, 0.946921443737, 7.575371549894, 0.894832433865, 0.220806794055, 1.030023094688), (16, 405, 437, 0.927813163482, 7.422505307856, 0.741966191827, 0.067940552017, 1.009237875289), (60, 313, 433, 0.91932059448, 7.354564755839, 0.67402563981, 0.0, 1.0), (67, 291, 425, 0.902335456476, 7.218683651805, 0.538144535776, -0.135881104034, 0.981524249423), (66, 249, 381, 0.909307875895, 7.27446300716, 0.593923891131, -0.080101748679, 0.989108567082), (66, 260, 392, 0.832271762208, 6.658174097665, -0.022365018365, -0.696390658174, 0.905311778291), (21, 309, 351, 0.745222929936, 5.96178343949, -0.718755676539, -1.392781316348, 0.810623556582), (47, 329, 423, 0.898089171975, 7.184713375796, 0.504174259767, -0.169851380042, 0.976905311778), (55, 328, 438, 0.929936305732, 7.43949044586, 0.758951329831, 0.084925690021, 1.011547344111)], 0.589523980963135, [], [(7.35593220339, 0.001367447551, 1.000185931812, 0.919491525424), (7.353191489362, -0.001373266477, 0.999813276989, 0.91914893617)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.698269633459, 4.776866319734, 1.356861359822, 4.348921725652, 0.575664607584, 6.253041125688, 3.65893899432, 4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.097631184921, 1.014614267385, -0.576394454889, 0.92162765928, 1.559392668698), (0.211022234441, 1.031587605547, -0.463003405368, 0.937045437665, 3.370506315031), (-4.72300196104, 0.293020835743, -5.397027600849, 0.266166281755, -75.437112007429), (-0.406371309217, 0.939170880949, -1.080396949026, 0.853098451792, -6.490676527949), (-5.850030641453, 0.124317582781, -6.524056281262, 0.112924218108, -93.438330194769), (2.340692306476, 1.350374762549, 1.666666666667, 1.226616628176, 37.386194025569), (-1.401805974009, 0.790165741168, -2.075831613818, 0.71774922341, -22.390038188911), (0.020097826646, 1.003008413887, -0.653927813163, 0.911085450346, 0.321008124136), (-6.660441289383, 0.003008413887, -7.334466929193, 0.002732701025, -106.382436363733), (0.359800586731, 1.053858016618, -0.314225053079, 0.95727482679, 5.746835886469), (1.319460883971, 1.197508144336, 0.645435244161, 1.087759815242, 21.074799315058), (0.0, 1.0, -0.67402563981, 0.908352749322, 0.0), (0.004246284501, 1.000635620034, -0.669779355308, 0.908930116527, 0.067822847029), (0.511115333778, 1.076508096862, -0.162910306031, 0.977849089451, 8.163677466366), (-0.68696923549, 0.897168593199, -1.3609948753, 0.814945558237, -10.972465307198), (0.293366919456, 1.043913659416, -0.380658720353, 0.948241842585, 4.685738719751), (-0.194147930854, 0.97093828395, -0.868173570663, 0.881954459647, -3.100985205304), (0.184701840492, 1.027647744783, -0.489323799318, 0.933466654308, 2.950109600651), (0.094970887194, 1.014216051361, -0.579054752616, 0.92126593866, 1.516901647258), (0.0, 1.0, -0.67402563981, 0.908352749322, 0.0), (0.167156380737, 1.025021390914, -0.506869259072, 0.93108099855, 2.669868596382), (-0.528159700629, 0.920940557123, -1.202185340438, 0.836538887025, -8.435914874227), (0.369726898004, 1.055343871442, -0.304298741806, 0.958624507104, 5.905381714205), (-0.201175666464, 0.969886312621, -0.875201306273, 0.880998898599, -3.213234169575), (0.047923549253, 1.007173605067, -0.626102090556, 0.914868913207, 0.765448370049), (-0.054750609422, 0.991804462414, -0.728776249232, 0.900908310223, -0.874492089886), (-0.187221477956, 0.971975094419, -0.861247117766, 0.882896249288, -2.990353956927), (0.234595678216, 1.035116279411, -0.439429961594, 0.940250718271, 3.747027970772), (0.223602416104, 1.033470714297, -0.450423223706, 0.938755964675, 3.57144050498), (0.202547144894, 1.030318981953, -0.471478494916, 0.935893079935, 3.235139807732), (0.309166334236, 1.0462786504, -0.364859305573, 0.950390088648, 4.938091403963), (0.258236513792, 1.038655041054, -0.415789126017, 0.943465162138, 4.124626027272), (0.325021341142, 1.048651962888, -0.349004298668, 0.95254589357, 5.191332021197), (-6.61793064872, 0.009371768688, -7.291956288529, 0.008512871854, -105.703444487869), (0.32299278514, 1.048348311346, -0.351032854669, 0.952270070858, 5.158931355778), (-6.660801648883, 0.002954472207, -7.334827288693, 0.002683702952, -106.388192126743), (-5.257581542286, 0.21300041045, -5.931607182096, 0.193479508439, -83.975567015498), (-0.488853417947, 0.926824256328, -1.162879057756, 0.841883361373, -7.808103902784), (-6.625404273702, 0.00825305284, -7.299429913512, 0.007496683238, -105.822815322258)], [(86.674731810364, 1.844986645807, 25.589227579299, 1.15635529028), (84.606549992182, 1.824824068076, 23.521045761117, 1.143718286387), (105.071742243639, 2.024337972477, 43.986238012574, 1.268764697624), (161.065836104842, 2.570220960155, 99.980331873777, 1.610899792265), (116.089876458517, 2.131753087342, 55.004372227452, 1.336087697827), (74.424731810364, 1.725562146938, 13.339227579299, 1.081505344146), (74.424731810364, 1.725562146938, 13.339227579299, 1.081505344146), (96.314328413336, 1.938962482021, 35.228824182271, 1.215255150402), (116.297198720966, 2.133774259366, 55.211694489901, 1.33735447825), (69.24632439307, 1.675078170549, 8.160820162005, 1.049864240779), (62.66816856454, 1.610948132728, 1.582664333476, 1.009670395111), (-78.854168893791, 0.231255542535, -139.939673124856, 0.144940653432), (-95.80186572915, 0.066033485264, -156.887369960215, 0.041386841577), (-102.263166278808, 0.003042662392, -163.348670509873, 0.001907004997)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.110403397028, 0.110403397028), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.076433121019, 0.186836518047), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.084925690021, 0.271762208068), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.059447983015, 0.331210191083), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.014861995754, 0.346072186837), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.048832271762, 0.394904458599), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.012738853503, 0.407643312102), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.03821656051, 0.445859872611), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.023354564756, 0.469214437367), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.469214437367), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.033970276008, 0.503184713376)], [('DT', 6, 0.012738853503, 6.294620748892, (2, 0.333333333333), 0.055580874201, 0.012002961166, 7.353191489362, -0.001373266477, 0.999813276989, 6.68109215425, 0.000553038221, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34623655914, -0.008328196699, 0.998867615287, 6.667022364246, -0.013516751783, 0.918279569892, -0.001041024587, -0.001041024587, -0.008328196699), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('KD', 3, 0.006369426752, 7.294620748892, (3, 1.0), 0.032205387295, 0.006954910634, 7.370212765957, 0.015648010119, 1.002127659574, 6.678655458446, -0.001883657583, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.367521367521, 0.012956611683, 1.001761710191, 6.667384165276, -0.013154950753, 0.92094017094, 0.00161957646, 0.00161957646, 0.012956611683), ('KI_PID', 3, 0.006369426752, 7.294620748892, (2, 0.666666666667), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('KP', 3, 0.006369426752, 7.294620748892, (3, 1.0), 0.032205387295, 0.006954910634, 7.370212765957, 0.015648010119, 1.002127659574, 6.678655458446, -0.001883657583, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.367521367521, 0.012956611683, 1.001761710191, 6.667384165276, -0.013154950753, 0.92094017094, 0.00161957646, 0.00161957646, 0.012956611683), ('Q_START', 4, 0.008492569002, 6.879583249613, (3, 0.75), 0.040497356543, 0.00874560188, 7.370212765957, 0.015648010119, 1.002127659574, 6.679698490352, -0.000840625677, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.366167023555, 0.011602267716, 1.001577560073, 6.66652973132, -0.014009384709, 0.920770877944, 0.001450283464, 0.001450283464, 0.011602267716), ('Q_STEP', 5, 0.010615711253, 6.557655154725, (5, 1.0), 0.04825286817, 0.010420442483, 7.370212765957, 0.015648010119, 1.002127659574, 6.680474081792, -6.5034237e-05, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.364806866953, 0.010242111114, 1.001392619612, 6.666460508509, -0.01407860752, 0.920600858369, 0.001280263889, 0.001280263889, 0.010242111114), ('T_END', 3, 0.006369426752, 7.294620748892, (2, 0.666666666667), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('_', 15, 0.031847133758, 4.972692654004, (13, 0.866666666667), 0.109770952004, 0.023705573059, 7.353191489362, -0.001373266477, 0.999813276989, 6.684071421262, 0.003532305233, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.385964912281, 0.031400156442, 1.004269478546, 6.690025040516, 0.009485924487, 0.923245614035, 0.003925019555, 0.003925019555, 0.031400156442), ('abs', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('ap', 4, 0.008492569002, 6.879583249613, (2, 0.5), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34903640257, -0.005528353269, 0.999248309934, 6.66652973132, -0.014009384709, 0.918629550321, -0.000691044159, -0.000691044159, -0.005528353269), ('args', 6, 0.012738853503, 6.294620748892, (4, 0.666666666667), 0.055580874201, 0.012002961166, 7.353191489362, -0.001373266477, 0.999813276989, 6.68109215425, 0.000553038221, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.38064516129, 0.026080405452, 1.003546152127, 6.667022364246, -0.013516751783, 0.922580645161, 0.003260050681, 0.003260050681, 0.026080405452), ('ax', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.370212765957, 0.015648010119, 1.002127659574, 6.678655458446, -0.001883657583, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.367521367521, 0.012956611683, 1.001761710191, 6.667384165276, -0.013154950753, 0.92094017094, 0.00161957646, 0.00161957646, 0.012956611683), ('axes', 9, 0.019108280255, 5.70965824817, (8, 0.888888888889), 0.075623570382, 0.016331279268, 7.353191489362, -0.001373266477, 0.999813276989, 6.682430857406, 0.001891741376, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.445887445887, 0.091322690049, 1.012417144057, 6.671618171492, -0.008920944537, 0.930735930736, 0.011415336256, 0.011415336256, 0.091322690049), ('bench', 4, 0.008492569002, 6.879583249613, (0, 0.0), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34903640257, -0.005528353269, 0.999248309934, 6.66652973132, -0.014009384709, 0.918629550321, -0.000691044159, -0.000691044159, -0.005528353269), ('c', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('col', 9, 0.019108280255, 5.70965824817, (8, 0.888888888889), 0.075623570382, 0.016331279268, 7.353191489362, -0.001373266477, 0.999813276989, 6.682430857406, 0.001891741376, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.445887445887, 0.091322690049, 1.012417144057, 6.671618171492, -0.008920944537, 0.930735930736, 0.011415336256, 0.011415336256, 0.091322690049), ('ctl', 5, 0.010615711253, 6.557655154725, (2, 0.4), 0.04825286817, 0.010420442483, 7.353191489362, -0.001373266477, 0.999813276989, 6.680474081792, -6.5034237e-05, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.347639484979, -0.00692527086, 0.999058371081, 6.666460508509, -0.01407860752, 0.918454935622, -0.000865658858, -0.000865658858, -0.00692527086), ('default', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('e', 7, 0.014861995754, 6.072228327555, (3, 0.428571428571), 0.062553366486, 0.013508704919, 7.370212765957, 0.015648010119, 1.002127659574, 6.681606143442, 0.001067027413, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.344827586207, -0.009737169632, 0.99867603727, 6.668113963956, -0.012425152073, 0.918103448276, -0.001217146204, -0.001217146204, -0.009737169632), ('err', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('f', 6, 0.012738853503, 6.294620748892, (2, 0.333333333333), 0.055580874201, 0.012002961166, 7.353191489362, -0.001373266477, 0.999813276989, 6.68109215425, 0.000553038221, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34623655914, -0.008328196699, 0.998867615287, 6.667022364246, -0.013516751783, 0.918279569892, -0.001041024587, -0.001041024587, -0.008328196699), ('fig', 4, 0.008492569002, 6.879583249613, (0, 0.0), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34903640257, -0.005528353269, 0.999248309934, 6.66652973132, -0.014009384709, 0.918629550321, -0.000691044159, -0.000691044159, -0.005528353269), ('float', 7, 0.014861995754, 6.072228327555, (7, 1.0), 0.062553366486, 0.013508704919, 7.387234042553, 0.032669286715, 1.00444204216, 6.681606143442, 0.001067027413, 0.923404255319, 0.004083660839, 0.004083660839, 0.032669286715, 7.431034482759, 0.07646972692, 1.010397587003, 6.668113963956, -0.012425152073, 0.928879310345, 0.009558715865, 0.009558715865, 0.07646972692), ('gazebo', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('inertia', 4, 0.008492569002, 6.879583249613, (0, 0.0), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.331905781585, -0.022658974254, 0.996919059794, 6.66652973132, -0.014009384709, 0.916488222698, -0.002832371782, -0.002832371782, -0.022658974254), ('join', 3, 0.006369426752, 7.294620748892, (3, 1.0), 0.032205387295, 0.006954910634, 7.370212765957, 0.015648010119, 1.002127659574, 6.678655458446, -0.001883657583, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.367521367521, 0.012956611683, 1.001761710191, 6.667384165276, -0.013154950753, 0.92094017094, 0.00161957646, 0.00161957646, 0.012956611683), ('k', 4, 0.008492569002, 6.879583249613, (2, 0.5), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34903640257, -0.005528353269, 0.999248309934, 6.66652973132, -0.014009384709, 0.918629550321, -0.000691044159, -0.000691044159, -0.005528353269), ('key', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('ki', 8, 0.016985138004, 5.879583249613, (3, 0.375), 0.069221512566, 0.014948723624, 7.370212765957, 0.015648010119, 1.002127659574, 6.682046156411, 0.001507040382, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.360691144708, 0.00612638887, 1.000833004953, 6.669663659895, -0.010875456134, 0.920086393089, 0.000765798609, 0.000765798609, 0.00612638887), ('label', 4, 0.008492569002, 6.879583249613, (2, 0.5), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34903640257, -0.005528353269, 0.999248309934, 6.66652973132, -0.014009384709, 0.918629550321, -0.000691044159, -0.000691044159, -0.005528353269), ('len', 8, 0.016985138004, 5.879583249613, (5, 0.625), 0.069221512566, 0.014948723624, 7.353191489362, -0.001373266477, 0.999813276989, 6.682046156411, 0.001507040382, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.39524838013, 0.040683624291, 1.005531751455, 6.669663659895, -0.010875456134, 0.924406047516, 0.005085453036, 0.005085453036, 0.040683624291), ('math', 6, 0.012738853503, 6.294620748892, (5, 0.833333333333), 0.055580874201, 0.012002961166, 7.353191489362, -0.001373266477, 0.999813276989, 6.68109215425, 0.000553038221, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.363440860215, 0.008876104376, 1.001206883707, 6.667022364246, -0.013516751783, 0.920430107527, 0.001109513047, 0.001109513047, 0.008876104376), ('max', 8, 0.016985138004, 5.879583249613, (2, 0.25), 0.069221512566, 0.014948723624, 7.353191489362, -0.001373266477, 0.999813276989, 6.682046156411, 0.001507040382, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.343412526998, -0.011152228841, 0.998483631702, 6.669663659895, -0.010875456134, 0.917926565875, -0.001394028605, -0.001394028605, -0.011152228841), ('name', 6, 0.012738853503, 6.294620748892, (4, 0.666666666667), 0.055580874201, 0.012002961166, 7.353191489362, -0.001373266477, 0.999813276989, 6.68109215425, 0.000553038221, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34623655914, -0.008328196699, 0.998867615287, 6.667022364246, -0.013516751783, 0.918279569892, -0.001041024587, -0.001041024587, -0.008328196699), ('open', 3, 0.006369426752, 7.294620748892, (2, 0.666666666667), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('os', 5, 0.010615711253, 6.557655154725, (4, 0.8), 0.04825286817, 0.010420442483, 7.353191489362, -0.001373266477, 0.999813276989, 6.680474081792, -6.5034237e-05, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.381974248927, 0.027409493088, 1.003726868142, 6.666460508509, -0.01407860752, 0.922746781116, 0.003426186636, 0.003426186636, 0.027409493088), ('out', 3, 0.006369426752, 7.294620748892, (2, 0.666666666667), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('out_dir', 4, 0.008492569002, 6.879583249613, (4, 1.0), 0.040497356543, 0.00874560188, 7.370212765957, 0.015648010119, 1.002127659574, 6.679698490352, -0.000840625677, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.38329764454, 0.028732888701, 1.003906810213, 6.66652973132, -0.014009384709, 0.922912205567, 0.003591611088, 0.003591611088, 0.028732888701), ('p', 12, 0.025477707006, 5.294620748892, (8, 0.666666666667), 0.093501947624, 0.020192202127, 7.353191489362, -0.001373266477, 0.999813276989, 6.683359532279, 0.00282041625, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.337690631808, -0.01687412403, 0.997705625745, 6.679539369755, -0.000999746274, 0.917211328976, -0.002109265504, -0.002109265504, -0.01687412403), ('path', 9, 0.019108280255, 5.70965824817, (5, 0.555555555556), 0.075623570382, 0.016331279268, 7.353191489362, -0.001373266477, 0.999813276989, 6.682430857406, 0.001891741376, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.359307359307, 0.004742603469, 1.000644851684, 6.671618171492, -0.008920944537, 0.919913419913, 0.000592825434, 0.000592825434, 0.004742603469), ('payload', 6, 0.012738853503, 6.294620748892, (2, 0.333333333333), 0.055580874201, 0.012002961166, 7.353191489362, -0.001373266477, 0.999813276989, 6.68109215425, 0.000553038221, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34623655914, -0.008328196699, 0.998867615287, 6.667022364246, -0.013516751783, 0.918279569892, -0.001041024587, -0.001041024587, -0.008328196699), ('payload_kg', 5, 0.010615711253, 6.557655154725, (2, 0.4), 0.04825286817, 0.010420442483, 7.353191489362, -0.001373266477, 0.999813276989, 6.680474081792, -6.5034237e-05, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.347639484979, -0.00692527086, 0.999058371081, 6.666460508509, -0.01407860752, 0.918454935622, -0.000865658858, -0.000865658858, -0.00692527086), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, (2, 0.666666666667), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('q', 6, 0.012738853503, 6.294620748892, (4, 0.666666666667), 0.055580874201, 0.012002961166, 7.353191489362, -0.001373266477, 0.999813276989, 6.68109215425, 0.000553038221, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34623655914, -0.008328196699, 0.998867615287, 6.667022364246, -0.013516751783, 0.918279569892, -0.001041024587, -0.001041024587, -0.008328196699), ('qd', 6, 0.012738853503, 6.294620748892, (2, 0.333333333333), 0.055580874201, 0.012002961166, 7.353191489362, -0.001373266477, 0.999813276989, 6.68109215425, 0.000553038221, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34623655914, -0.008328196699, 0.998867615287, 6.667022364246, -0.013516751783, 0.918279569892, -0.001041024587, -0.001041024587, -0.008328196699), ('qdes', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('qq', 4, 0.008492569002, 6.879583249613, (2, 0.5), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.331905781585, -0.022658974254, 0.996919059794, 6.66652973132, -0.014009384709, 0.916488222698, -0.002832371782, -0.002832371782, -0.022658974254), ('r', 18, 0.03821656051, 4.70965824817, (17, 0.944444444444), 0.124757439597, 0.026941978229, 7.353191489362, -0.001373266477, 0.999813276989, 6.684648850409, 0.00410973438, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.487858719647, 0.133293963808, 1.018123977181, 6.70263625353, 0.022097137501, 0.935982339956, 0.016661745476, 0.016661745476, 0.133293963808), ('rows', 18, 0.03821656051, 4.70965824817, (11, 0.611111111111), 0.124757439597, 0.026941978229, 7.353191489362, -0.001373266477, 0.999813276989, 6.684648850409, 0.00410973438, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.381898454746, 0.027333698907, 1.003716562409, 6.70263625353, 0.022097137501, 0.922737306843, 0.003416712363, 0.003416712363, 0.027333698907), ('run_step', 3, 0.006369426752, 7.294620748892, (3, 1.0), 0.032205387295, 0.006954910634, 7.370212765957, 0.015648010119, 1.002127659574, 6.678655458446, -0.001883657583, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.367521367521, 0.012956611683, 1.001761710191, 6.667384165276, -0.013154950753, 0.92094017094, 0.00161957646, 0.00161957646, 0.012956611683), ('series', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('sqrt', 3, 0.006369426752, 7.294620748892, (3, 1.0), 0.032205387295, 0.006954910634, 7.370212765957, 0.015648010119, 1.002127659574, 6.678655458446, -0.001883657583, 0.921276595745, 0.001956001265, 0.001956001265, 0.015648010119, 7.367521367521, 0.012956611683, 1.001761710191, 6.667384165276, -0.013154950753, 0.92094017094, 0.00161957646, 0.00161957646, 0.012956611683), ('ss', 3, 0.006369426752, 7.294620748892, (0, 0.0), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('stats', 4, 0.008492569002, 6.879583249613, (3, 0.75), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.366167023555, 0.011602267716, 1.001577560073, 6.66652973132, -0.014009384709, 0.920770877944, 0.001450283464, 0.001450283464, 0.011602267716), ('sum', 7, 0.014861995754, 6.072228327555, (5, 0.714285714286), 0.062553366486, 0.013508704919, 7.353191489362, -0.001373266477, 0.999813276989, 6.681606143442, 0.001067027413, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.362068965517, 0.007504209679, 1.001020347217, 6.668113963956, -0.012425152073, 0.92025862069, 0.00093802621, 0.00093802621, 0.007504209679), ('t', 9, 0.019108280255, 5.70965824817, (4, 0.444444444444), 0.075623570382, 0.016331279268, 7.353191489362, -0.001373266477, 0.999813276989, 6.682430857406, 0.001891741376, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.341991341991, -0.012573413847, 0.99829039321, 6.671618171492, -0.008920944537, 0.917748917749, -0.001571676731, -0.001571676731, -0.012573413847), ('tau', 8, 0.016985138004, 5.879583249613, (4, 0.5), 0.069221512566, 0.014948723624, 7.353191489362, -0.001373266477, 0.999813276989, 6.682046156411, 0.001507040382, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.308855291577, -0.045709464262, 0.9937848852, 6.669663659895, -0.010875456134, 0.913606911447, -0.005713683033, -0.005713683033, -0.045709464262), ('taus', 4, 0.008492569002, 6.879583249613, (0, 0.0), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34903640257, -0.005528353269, 0.999248309934, 6.66652973132, -0.014009384709, 0.918629550321, -0.000691044159, -0.000691044159, -0.005528353269), ('tip', 3, 0.006369426752, 7.294620748892, (2, 0.666666666667), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('track', 4, 0.008492569002, 6.879583249613, (2, 0.5), 0.040497356543, 0.00874560188, 7.353191489362, -0.001373266477, 0.999813276989, 6.679698490352, -0.000840625677, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.34903640257, -0.005528353269, 0.999248309934, 6.66652973132, -0.014009384709, 0.918629550321, -0.000691044159, -0.000691044159, -0.005528353269), ('w', 3, 0.006369426752, 7.294620748892, (2, 0.666666666667), 0.032205387295, 0.006954910634, 7.353191489362, -0.001373266477, 0.999813276989, 6.678655458446, -0.001883657583, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.350427350427, -0.004137405411, 0.999437437082, 6.667384165276, -0.013154950753, 0.918803418803, -0.000517175676, -0.000517175676, -0.004137405411), ('x', 18, 0.03821656051, 4.70965824817, (16, 0.888888888889), 0.124757439597, 0.026941978229, 7.353191489362, -0.001373266477, 0.999813276989, 6.684648850409, 0.00410973438, 0.91914893617, -0.00017165831, -0.00017165831, -0.001373266477, 7.487858719647, 0.133293963808, 1.018123977181, 6.70263625353, 0.022097137501, 0.935982339956, 0.016661745476, 0.016661745476, 0.133293963808)], (63, (0.008437468074, -0.004137405411, -0.045709464262, 0.133293963808), (0.00213906044, -0.001373266477, -0.001373266477, 0.032669286715)), ((0, 6, 33, 4, 18, 2), ([], ['inertia', 'max', 'p', 'qq', 't', 'tau'], ['DT', 'INTEGRAL_CLAMP', 'KI_PID', 'T_END', 'abs', 'ap', 'bench', 'c', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'gazebo', 'k', 'key', 'label', 'name', 'open', 'out', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'series', 'ss', 'taus', 'tip', 'track', 'w'], ['ki', 'math', 'path', 'sum'], ['KD', 'KP', 'Q_START', 'Q_STEP', '_', 'args', 'ax', 'axes', 'col', 'float', 'join', 'len', 'os', 'out_dir', 'rows', 'run_step', 'sqrt', 'stats'], ['r', 'x']), [('r', 18, 4.70965824817, 0.944444444444, 0.133293963808, -0.001373266477), ('rows', 18, 4.70965824817, 0.611111111111, 0.027333698907, -0.001373266477), ('x', 18, 4.70965824817, 0.888888888889, 0.133293963808, -0.001373266477), ('_', 15, 4.972692654004, 0.866666666667, 0.031400156442, -0.001373266477), ('p', 12, 5.294620748892, 0.666666666667, -0.01687412403, -0.001373266477), ('axes', 9, 5.70965824817, 0.888888888889, 0.091322690049, -0.001373266477), ('col', 9, 5.70965824817, 0.888888888889, 0.091322690049, -0.001373266477), ('path', 9, 5.70965824817, 0.555555555556, 0.004742603469, -0.001373266477), ('t', 9, 5.70965824817, 0.444444444444, -0.012573413847, -0.001373266477), ('ki', 8, 5.879583249613, 0.375, 0.00612638887, 0.015648010119)], [('INTEGRAL_CLAMP', 3, 7.294620748892, 0.0, -0.004137405411, -0.001373266477), ('KD', 3, 7.294620748892, 1.0, 0.012956611683, 0.015648010119), ('KI_PID', 3, 7.294620748892, 0.666666666667, -0.004137405411, -0.001373266477), ('KP', 3, 7.294620748892, 1.0, 0.012956611683, 0.015648010119), ('T_END', 3, 7.294620748892, 0.666666666667, -0.004137405411, -0.001373266477), ('abs', 3, 7.294620748892, 0.0, -0.004137405411, -0.001373266477), ('ax', 3, 7.294620748892, 0.0, 0.012956611683, 0.015648010119), ('c', 3, 7.294620748892, 0.0, -0.004137405411, -0.001373266477), ('default', 3, 7.294620748892, 0.0, -0.004137405411, -0.001373266477), ('err', 3, 7.294620748892, 0.0, -0.004137405411, -0.001373266477)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-repair inventory")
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
