import ast,collections,math,os,unittest
# Distinct case-sensitively; Lempel-Ziv LZ78/LZ77/LZW profile.
# B_lz78 convention: complete phrase charged ceil(log2(max(dict size before adding,1)))
# + ceil(log2(max(V,1))) (0 literal charge if V<=1); incomplete charged index bits only.
# LZ77 bits: literal ceil(log2 V)+1, match ceil(log2 window)+ceil(log2 max_match)+1.
# LZW bits: per emitted code ceil(log2(code_bound)), code_bound=dictionary size at emission.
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
 base=B0/N if N else 0.0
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
 plens=[len(p) for p,_ in phrases]
 incomplete=1 if c0>comp0 else 0
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  c0,comp0,incomplete,plens[-1] if incomplete else 0,len(dic0),
  sum(plens)/c0 if c0 else 0.0,med7(sorted(plens)) if plens else 0.0,
  math.sqrt(sum((l-sum(plens)/c0)**2 for l in plens)/c0) if c0 else 0.0,
  min(plens) if plens else 0,max(plens) if plens else 0,
  c0/N if N else 0.0,c0*math.log2(N)/N if N>1 else 0.0,
  c0*math.log2(c0)/N if N and c0>1 else 0.0,
  B0,B0/N if N else 0.0,(B0/N-Hbits) if N else 0.0,
  (B0/N)/Hbits if N and Hbits else 0.0,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed,
  Lideal/N if N else 0.0,(Lideal+2)/N if N else 0.0,A05/N if N else 0.0))
 totals=(N*fixed,8*N,N*Lhuff,Lideal,Lideal+2)
 comp_rows=[tuple(r12(v) for v in (B0-Tx,B0/Tx if Tx else 0.0,Tx-B0)) for Tx in totals]
 dist=sorted(collections.Counter(plens).items())
 longest=sorted(p for p,_ in phrases if len(p)==max(plens)) if plens else []
 cw_top=(len(longest),longest[:10])
 cw_bot=([p for p,_ in phrases[:10]],[p for p,_ in phrases[-10:]])
 newsym=collections.Counter(p[-1] for p,ok in phrases if ok)
 max_ids=sorted(collections.Counter(newsym.values()).items())
 reuse_items=sorted(((cnt,ph) for ph,cnt in reuse0.items()),key=lambda z:(-z[0],z[1]))
 min_ids=(reuse_items[:10],
  sorted(((cnt,ph) for ph,cnt in reuse0.items()),key=lambda z:(z[0],z[1]))[:10])
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128,256) if k<=N]+[N]))
 pref=[]; prev=None
 for k in ks:
  _,ck,_,Bk,_,_=lz78(x[:k],V)
  row=[k,ck,Bk/k if k else 0.0]
  row+=[ck-prev[0],ck/prev[0] if prev and prev[0] else 0.0] if prev else [0,0.0]
  pref.append(tuple(r12(v) for v in row)); prev=(ck,Bk)
 merges=pref
 def var_row(seq,Vv=None):
  _,cv,_,Bv,_,_=lz78(seq,Vv)
  n=len(seq)
  return tuple(r12(v) for v in (cv,Bv/n if n else 0.0,
   cv*math.log2(n)/n if n>1 else 0.0,cv-c0,cv/c0 if c0 else 0.0,
   (Bv/n-base) if n else 0.0,(Bv/n)/base if n and base else 0.0))
 first_pos={}
 for i,tok in enumerate(x):
  if tok not in first_pos: first_pos[tok]=i
 rank={v:i for i,(v,_) in enumerate(sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])))}
 alpha_rank={v:i for i,v in enumerate(sorted(freq))}
 def capped(k):
  seen=collections.Counter(); out=[]
  for tok in x:
   seen[tok]+=1
   out.append(tok if seen[tok]<=k else "\x00overflow")
  return out
 fulls=[var_row(list(reversed(x))),
  var_row([first_pos[t] for t in x]),
  var_row([alpha_rank[t] for t in x]),
  var_row([rank[t] for t in x]),
  var_row(["\x00hapax" if freq[t]==1 else t for t in x]),
  var_row([t for t in x if freq[t]>=2]),
  var_row(["\x00dis" if freq[t]<=2 else t for t in x]),
  var_row(capped(2)),var_row(capped(5)),var_row(capped(10))]
 # LZ77
 def lz77(window):
  i=0; lits=0; matches=[]; maxlen=0
  while i<N:
   best=0
   lo=max(0,i-window)
   for j in range(lo,i):
    l=0
    while i+l<N and x[j+l]==x[i+l] and l<window: l+=1
    if l>best: best=l
   if best>=2:
    matches.append(best); maxlen=max(maxlen,best); i+=best
   else:
    lits+=1; i+=1
  bits=lits*(fixed+1)+len(matches)*(math.ceil(math.log2(max(window,1)))+
   (math.ceil(math.log2(maxlen)) if maxlen>1 else 0)+1)
  return tuple(r12(v) for v in (lits+len(matches),lits,len(matches),
   sum(matches)/len(matches) if matches else 0.0,maxlen,bits,bits/N if N else 0.0))
 dd=[lz77(w) for w in (16,64,256,N)]
 # LZW
 dic_lzw={(v,):i for i,v in enumerate(sorted(freq))}
 codes=[]; cur=()
 for tok in x:
  nxt=cur+(tok,)
  if nxt in dic_lzw: cur=nxt
  else:
   codes.append((dic_lzw[cur],len(dic_lzw)))
   dic_lzw[nxt]=len(dic_lzw); cur=(tok,)
 if cur: codes.append((dic_lzw[cur],len(dic_lzw)))
 bits_lzw=sum(math.ceil(math.log2(max(bound,1))) if bound>1 else 0 for _,bound in codes)
 grids=[tuple(r12(v) for v in (len(codes),len(dic_lzw),
  max(len(p) for p in dic_lzw) if dic_lzw else 0,bits_lzw,bits_lzw/N if N else 0.0)),
  tuple(r12(v) for v in (N/2,c0*math.log2(N/2)/(N/2) if N>2 else 0.0)),
  tuple(r12(v) for v in (2*N,c0*math.log2(2*N)/(2*N) if N else 0.0)),
  tuple(r12(v) for v in (V1,math.ceil(math.log2(max(V1,1))) if V1>1 else 0)),
  tuple(r12(v) for v in (V-V1,math.ceil(math.log2(max(V-V1,1))) if V-V1>1 else 0))]
 neigh=()
 dd=[]
 variants=[]
 fs_add=fs+[1]; fs_rem=list(fs)
 if 1 in fs_rem: fs_rem.remove(1)
 sens=[]
 for fs2 in (fs_add,fs_rem):
  w2={}
  for j,f in enumerate([f for f in fs2 if f>0]): w2["\x00%d"%j]=f
  # rebuild with distinct ids preserving freq multiset only for L/H/max
  l2,_,_=huff(w2); L2=L_of(w2,l2); Hb2=Hbits_of(w2)
  sens.append(tuple(r12(v) for v in (L2,L2-base,L2/base if base else 0.0,
   Hb2,Hb2-Hbits,(L2-Hb2)-(base-Hbits),max(l2.values()) if l2 else 0)))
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
 ent_comps=[Lhuff*math.log(2),(Lhuff-Hbits)*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),(Lideal/N)*math.log(2),((Lideal+2)/N)*math.log(2),(A05/N)*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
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
 spectrum=[]; ct=0; ck=0; cs1=0.0; cs2=0.0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs; qk=0.0
  sh1=(obs*(k/N)*(-math.log(k/N))/H) if N and H and k<N else 0.0
  sh2=(obs*(-qk*math.log(qk))/base) if qk>0 and base else 0.0
  cs1+=sh1; cs2+=sh2
  ids_k=[v for v,f in freq.items() if f==k]
  ib=sum(newsym.get(v,0) for v in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/comp0) if comp0 else 0.0,
   r12(sum(-math.log2(ps[v]) for v in ids_k)/len(ids_k)) if ids_k else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(newsym.get(v,0) for v in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/comp0) if comp0 else 0.0,
  r12(sum(-math.log2(ps[v]) for v in ids_g)/len(ids_g)) if ids_g else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2); V2=len(f2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   _,c2,_,B2,_,_=lz78(seq2,V2)
   return Hb2,c2,B2/N2 if N2 else 0.0,c2*math.log2(N2)/N2 if N2>1 else 0.0,c2-c0
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(-math.log2(p)),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-c0),r12(Ho/c0) if c0 else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Lto-base),r12(Ao),r12(Ro),
   r12(Ht),r12(Ht-c0),r12(Ht/c0) if c0 else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(Ltt-base),r12(At),r12(Rt)))
  E.append((v,f,Ht-base,Ho-base))
 agg=(len(E),summ([e[2] for e in E]),summ([e[3] for e in E]))
 db=[sorted(e[0] for e in E if e[2]<-5),
  sorted(e[0] for e in E if -5<=e[2]<-1),
  sorted(e[0] for e in E if -1<=e[2]<0),
  sorted(e[0] for e in E if 0<=e[2]<1),
  sorted(e[0] for e in E if 1<=e[2]<5),
  sorted(e[0] for e in E if e[2]>=5)]
 agg2=(tuple(len(v) for v in db),tuple(db),
  [(e[0],e[1],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(e[0],e[1],r12(e[2]),r12(e[3])) for e in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 205, 205, 0, 0, 206, 1.736585365854, 2.0, 0.704603710645, 1, 4, 0.575842696629, 4.880689194798, 4.42217252921, 2820, 7.921348314607, 1.857462542883, 1.306315556197, 6.112359550562, 0.048473778839, 6.522471910112, 7, 6.063885771723, 6.069503749251, 6.541897298175), [(328, 1.131621187801, -328), (-28, 0.990168539326, 28), (644.0, 1.295955882353, -644.0), (661.256665266521, 1.306315556197, -661.256665266521), (659.256665266521, 1.305106420864, -659.256665266521)], [(1, 81), (2, 101), (3, 19), (4, 4)], (4, [('append', 'warnings', 'sorted', 'rcl_hits'), ('read', 'root', 'REQUIRED', 'documented'), ('read', 'root', 'REQUIRED', 'search'), ('read', 'root', 'REQUIRED', 'systems')]), ([('EXPECTED_SUBSCRIBE',), ('EXPECTED_PUBLISH',), ('EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES'), ('ROS2_ARTIFACT_SUFFIXES',), ('REQUIRED',), ('read',), ('root',), ('Path',), ('rel',), ('str',)], [('exc',), ('warning',), ('warnings', 'print'), ('warning', 'errors'), ('error',), ('errors', 'print', 'error'), ('print', '__name__'), ('exit',), ('sys',), ('main',)]), [(1, 42), (2, 37), (3, 10), (4, 5), (5, 2), (6, 1), (7, 1), (8, 2)], ([(81, ()), (9, ('errors',)), (7, ('warnings',)), (6, ('path',)), (6, ('rel',)), (6, ('str',)), (4, ('append',)), (4, ('root',)), (3, ('EXPECTED_SUBSCRIBE',)), (3, ('Path',))], [(1, ('add_argument',)), (1, ('append', 'errors')), (1, ('append', 'warnings', 'sorted')), (1, ('args',)), (1, ('artifacts',)), (1, ('base',)), (1, ('cases',)), (1, ('contract',)), (1, ('dst',)), (1, ('errors', '_'))]), [(1, 1, 7.0, 0, 0.0), (2, 2, 7.5, 1, 2.0), (4, 3, 6.0, 1, 1.5), (8, 7, 7.875, 4, 2.333333333333), (16, 13, 8.0, 6, 1.857142857143), (32, 23, 7.65625, 10, 1.769230769231), (64, 41, 7.34375, 18, 1.782608695652), (128, 72, 6.8828125, 31, 1.756097560976), (256, 143, 7.3828125, 71, 1.986111111111), (356, 205, 7.921348314607, 62, 1.433566433566)], [(204, 7.879213483146, 4.856880954823, -1, 0.99512195122, -0.042134831461, 0.994680851064), (205, 7.921348314607, 4.880689194798, 0, 1.0, 0.0, 1.0), (205, 7.921348314607, 4.880689194798, 0, 1.0, 0.0, 1.0), (205, 7.921348314607, 4.880689194798, 0, 1.0, 0.0, 1.0), (188, 7.205056179775, 4.475949115229, -17, 0.917073170732, -0.716292134831, 0.909574468085), (177, 7.407407407407, 4.556029168243, -28, 0.863414634146, -0.513940907199, 0.93511951668), (173, 6.087078651685, 4.11882551561, -32, 0.843902439024, -1.834269662921, 0.768439716312), (163, 6.13202247191, 3.880743115864, -42, 0.79512195122, -1.789325842697, 0.774113475177), (206, 7.963483146067, 4.904497434773, 1, 1.00487804878, 0.042134831461, 1.005319148936), (208, 8.047752808989, 4.952113914722, 3, 1.014634146341, 0.126404494382, 1.015957446809)], 0.5979897507806657, [(295, 394, 4, 2469, 6.935393258427), (178.0, 8.609692996338), (712, 2.728265945714), (32, 5), (68, 7)], [(6.12324929972, -1.798099014887, 0.773005939965, 6.074688480582, 0.010802708859, -1.808901723746, 8), (6.101408450704, -1.819939863903, 0.770248726401, 6.053033618081, -0.010852153643, -1.80908771026, 8)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.236764789041, 0.033599463133, 4.521033014776, 4.85203026392, 4.203165325908, 4.207059411192, 4.534497667742, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.048473778839, 1.007993847619, -1.808988764045, 0.771631205674, 0.649028761547), (-6.015411992885, 0.007993847619, -7.872874535768, 0.006119384846, -80.542006203878), (0.458586138389, 1.075625787763, -1.398876404494, 0.823404255319, 6.140135978523), (0.936114228277, 1.154375307108, -0.921348314607, 0.883687943262, 12.533890957192), (-0.0, 1.0, -1.857462542883, 0.765511820827, -0.0), (0.005617977528, 1.000926464933, -1.851844565355, 0.766221040686, 0.075220646808), (0.478011526451, 1.078829243235, -1.379451016432, 0.825856538351, 6.400227843829), (-0.552504742093, 0.908886024095, -2.409967284976, 0.69576299523, -7.397638003508), (0.209358937095, 1.034525541044, -1.648103605788, 0.791941530617, 2.803164410067), (-0.200160245632, 0.96699142214, -2.057622788516, 0.740243364287, -2.68000059922), (0.185427390534, 1.030578971556, -1.67203515235, 0.788920385023, 2.48273834883), (0.105689165948, 1.017429280486, -1.751773376935, 0.778854141068, 1.415101321329), (0.0, 1.0, -1.857462542883, 0.765511820827, 0.0), (0.132422115864, 1.021837831524, -1.72504042702, 0.782228939, 1.773036142836), (-0.386176480156, 0.936315343875, -2.24363902304, 0.716760463758, -5.170623142241), (0.323094682086, 1.05328178898, -1.534367860797, 0.806299660126, 4.326003592074), (-0.179917979484, 0.970329589597, -2.037380522367, 0.742798770935, -2.408971328464), (0.068375938267, 1.011275927819, -1.789086604617, 0.774143676864, 0.915504249847), (-0.03606102124, 0.994053149647, -1.893523564123, 0.760959436586, -0.482830934911), (-0.165055669796, 0.972780544356, -2.022518212679, 0.744675005775, -2.209975774957), (0.194371837518, 1.03205400709, -1.663090705365, 0.79004954216, 2.602498010404), (0.20059945091, 1.033081007536, -1.656863091973, 0.790835723141, 2.685881239524), (0.182542676731, 1.030103251216, -1.674919866153, 0.788556215479, 2.444114122042), (0.286619376895, 1.047266618747, -1.570843165988, 0.801694976209, 3.837625695358), (0.23295597089, 1.038416945777, -1.624506571993, 0.79492044694, 3.119111587846), (0.300947414782, 1.049629466338, -1.556515128101, 0.80350376397, 4.029467736727), (-5.989199129604, 0.012316630776, -7.846661672488, 0.009428526452, -80.191034965426), (0.283846761709, 1.046809384674, -1.573615781175, 0.801344958121, 3.80050238779), (-6.032763373653, 0.005132418261, -7.890225916537, 0.003928926849, -80.774328614906), (-4.652313128904, 0.232783514723, -6.509775671788, 0.178198532214, -62.291100482196), (-0.529216437397, 0.912726516079, -2.38667898028, 0.698702937241, -7.085824484574), (-5.970677946048, 0.015370973198, -7.828140488931, 0.011766661681, -79.94304974302)], [(55.363120125424, 1.827578215845, -120.156340550708, 0.504340717009), (53.768917226873, 1.803747774434, -121.750543449259, 0.497764439286), (64.253372458864, 1.960471361098, -111.266088217268, 0.541014071715), (114.682513718101, 2.71429554325, -60.836946958031, 0.749040313891), (80.511444023072, 2.203500038451, -95.00801665306, 0.608080562401), (54.102250560206, 1.808730503093, -121.417210115926, 0.499139479174), (54.102250560206, 1.808730503093, -121.417210115926, 0.499139479174), (65.012362919757, 1.971816891662, -110.507097756375, 0.544144998189), (74.026225872756, 2.106557791445, -101.493234803376, 0.581328261492), (48.870747454563, 1.730529021736, -126.648713221568, 0.477558902848), (42.978793770083, 1.642455002298, -132.540666906049, 0.453253888853), (-50.046486925309, 0.251895805996, -225.565947601441, 0.069513474338), (-61.597760039762, 0.079225227222, -237.117220715894, 0.021863090486), (-66.616850563389, 0.004198928645, -242.136311239521, 0.001158741478)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.156097560976, 8.475733430966), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.19512195122, 7.475733430966), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.151219512195, 6.890770930245), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.112195121951, 6.475733430966), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.092682926829, 6.153805336079), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.00487804878, 5.890770930245), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.029268292683, 5.668378508909), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.019512195122, 5.475733430966), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.048780487805, 5.305808429524), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.190243902439, 4.57705291574)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 205, 0, 1.0, 6.063201619417, -0.000684152306, 7.923943661972, 0.002595347365, 4.892094137888, 0, 204, -1, 0.99512195122, 6.042198655586, -0.021687116137, 7.97150997151, 0.050161656903, 4.914207273339, -1), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 205, 0, 1.0, 6.062174780046, -0.001710991677, 7.943661971831, 0.022313657224, 4.892094137888, 0, 204, -1, 0.99512195122, 6.042903872357, -0.020981899366, 7.948863636364, 0.027515321757, 4.902625142619, -1), ('Path', 8, 0.022471910112, 5.475733430966, 0.085291891892, 0.020292300035, 203, -2, 0.990243902439, 6.065282957646, 0.001397185922, 7.859154929577, -0.062193385029, 4.844366390202, -2, 202, -3, 0.985365853659, 6.044616580071, -0.019269191652, 7.974137931034, 0.052789616428, 4.900789040694, -3), ('REQUIRED', 11, 0.030898876404, 5.016301812329, 0.107436488872, 0.025560852487, 205, 0, 1.0, 6.066651834577, 0.002766062854, 7.943661971831, 0.022313657224, 4.892094137888, 0, 201, -4, 0.980487804878, 6.052006120113, -0.01187965161, 8.0, 0.078651685393, 4.911654964883, -4), ('_', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.943661971831, 0.022313657224, 4.892094137888, 0, 203, -2, 0.990243902439, 6.044649361406, -0.019236410317, 7.903682719547, -0.01766559506, 4.867125914374, -2), ('append', 16, 0.044943820225, 4.475733430966, 0.139431101511, 0.033172880603, 204, -1, 0.99512195122, 6.0682354239, 0.004349652177, 7.881690140845, -0.039658173762, 4.868230264045, -1, 201, -4, 0.980487804878, 6.072279857636, 0.008394085913, 8.097058823529, 0.175710508923, 4.971434053423, -4), ('args', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 204, -1, 0.99512195122, 6.062174780046, -0.001710991677, 7.901408450704, -0.019939863903, 4.868230264045, -1, 202, -3, 0.985365853659, 6.042903872357, -0.020981899366, 7.883522727273, -0.037825587334, 4.854560190241, -3), ('artifacts', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 204, -1, 0.99512195122, 6.062174780046, -0.001710991677, 7.901408450704, -0.019939863903, 4.868230264045, -1, 204, -1, 0.99512195122, 6.042903872357, -0.020981899366, 7.96875, 0.047401685393, 4.902625142619, -1), ('base', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 204, -1, 0.99512195122, 6.063201619417, -0.000684152306, 7.901408450704, -0.019939863903, 4.868230264045, -1, 202, -3, 0.985365853659, 6.042198655586, -0.021687116137, 7.905982905983, -0.015365408624, 4.86602877066, -3), ('bool', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.923943661972, 0.002595347365, 4.892094137888, 0, 204, -1, 0.99512195122, 6.044649361406, -0.019236410317, 7.926345609065, 0.004997294458, 4.8911019041, -1), ('check', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 205, 0, 1.0, 6.063201619417, -0.000684152306, 7.943661971831, 0.022313657224, 4.892094137888, 0, 202, -3, 0.985365853659, 6.042198655586, -0.021687116137, 7.905982905983, -0.015365408624, 4.86602877066, -3), ('documented', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.943661971831, 0.022313657224, 4.892094137888, 0, 204, -1, 0.99512195122, 6.044649361406, -0.019236410317, 7.946175637394, 0.024827322787, 4.8911019041, -1), ('dst', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 204, -1, 0.99512195122, 6.060793864566, -0.003091907158, 7.901408450704, -0.019939863903, 4.868230264045, -1, 203, -2, 0.990243902439, 6.044649361406, -0.019236410317, 7.903682719547, -0.01766559506, 4.867125914374, -2), ('errors', 23, 0.064606741573, 3.952171474909, 0.176986066975, 0.04210780525, 204, -1, 0.99512195122, 6.069750320557, 0.005864548834, 7.881690140845, -0.039658173762, 4.868230264045, -1, 194, -11, 0.946341463415, 6.113384848449, 0.049499076726, 7.951951951952, 0.030603637345, 4.881679889525, -11), ('failures', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 205, 0, 1.0, 6.063201619417, -0.000684152306, 7.923943661972, 0.002595347365, 4.892094137888, 0, 202, -3, 0.985365853659, 6.042198655586, -0.021687116137, 7.905982905983, -0.015365408624, 4.86602877066, -3), ('findall', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.943661971831, 0.022313657224, 4.892094137888, 0, 204, -1, 0.99512195122, 6.044649361406, -0.019236410317, 7.926345609065, 0.004997294458, 4.8911019041, -1), ('list', 7, 0.019662921348, 5.668378508909, 0.077256022676, 0.018380438714, 205, 0, 1.0, 6.064700405264, 0.000814633541, 7.923943661972, 0.002595347365, 4.892094137888, 0, 202, -3, 0.985365853659, 6.043168377395, -0.020717394328, 7.951289398281, 0.029941083674, 4.889142726918, -3), ('main', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 206, 1, 1.00487804878, 6.063201619417, -0.000684152306, 7.985915492958, 0.064567178351, 4.915958011732, 1, 203, -2, 0.990243902439, 6.042198655586, -0.021687116137, 7.948717948718, 0.027369634111, 4.890118022, -2), ('missing', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 205, 0, 1.0, 6.062174780046, -0.001710991677, 7.943661971831, 0.022313657224, 4.892094137888, 0, 202, -3, 0.985365853659, 6.042903872357, -0.020981899366, 7.883522727273, -0.037825587334, 4.854560190241, -3), ('name', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 205, 0, 1.0, 6.062174780046, -0.001710991677, 7.943661971831, 0.022313657224, 4.892094137888, 0, 203, -2, 0.990243902439, 6.042903872357, -0.020981899366, 7.90625, -0.015098314607, 4.87859266643, -2), ('needle', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 204, -1, 0.99512195122, 6.060793864566, -0.003091907158, 7.901408450704, -0.019939863903, 4.868230264045, -1, 201, -4, 0.980487804878, 6.044649361406, -0.019236410317, 7.818696883853, -0.102651430754, 4.819173934922, -4), ('ok', 9, 0.025280898876, 5.305808429524, 0.092975717364, 0.022120404542, 205, 0, 1.0, 6.065792280089, 0.001906508366, 7.943661971831, 0.022313657224, 4.892094137888, 0, 200, -5, 0.975609756098, 6.046606141692, -0.017279630031, 7.910662824207, -0.010685490399, 4.863856975549, -5), ('parser', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 205, 0, 1.0, 6.062174780046, -0.001710991677, 7.943661971831, 0.022313657224, 4.892094137888, 0, 203, -2, 0.990243902439, 6.042903872357, -0.020981899366, 7.926136363636, 0.00478804903, 4.87859266643, -2), ('path', 8, 0.022471910112, 5.475733430966, 0.085291891892, 0.020292300035, 204, -1, 0.99512195122, 6.065282957646, 0.001397185922, 7.901408450704, -0.019939863903, 4.868230264045, -1, 202, -3, 0.985365853659, 6.044616580071, -0.019269191652, 7.974137931034, 0.052789616428, 4.900789040694, -3), ('print', 7, 0.019662921348, 5.668378508909, 0.077256022676, 0.018380438714, 205, 0, 1.0, 6.064700405264, 0.000814633541, 7.943661971831, 0.022313657224, 4.892094137888, 0, 201, -4, 0.980487804878, 6.043168377395, -0.020717394328, 7.888252148997, -0.03309616561, 4.864939050052, -4), ('published', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 206, 1, 1.00487804878, 6.060793864566, -0.003091907158, 7.985915492958, 0.064567178351, 4.915958011732, 1, 205, 0, 1.0, 6.044649361406, -0.019236410317, 7.988668555241, 0.067320240634, 4.915077893826, 0), ('rcl_hits', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 205, 0, 1.0, 6.062174780046, -0.001710991677, 7.943661971831, 0.022313657224, 4.892094137888, 0, 204, -1, 0.99512195122, 6.042903872357, -0.020981899366, 7.96875, 0.047401685393, 4.902625142619, -1), ('re', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 205, 0, 1.0, 6.063201619417, -0.000684152306, 7.923943661972, 0.002595347365, 4.892094137888, 0, 204, -1, 0.99512195122, 6.042198655586, -0.021687116137, 7.97150997151, 0.050161656903, 4.914207273339, -1), ('read', 6, 0.016853932584, 5.890770930245, 0.068817493173, 0.016372778094, 206, 1, 1.00487804878, 6.064019912531, 0.000134140808, 7.985915492958, 0.064567178351, 4.915958011732, 1, 203, -2, 0.990243902439, 6.042331135586, -0.021554636137, 7.971428571429, 0.050080256822, 4.901702444863, -2), ('read_text', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.943661971831, 0.022313657224, 4.892094137888, 0, 202, -3, 0.985365853659, 6.044649361406, -0.019236410317, 7.8611898017, -0.060158512907, 4.843149924648, -3), ('rel', 16, 0.044943820225, 4.475733430966, 0.139431101511, 0.033172880603, 205, 0, 1.0, 6.0682354239, 0.004349652177, 7.943661971831, 0.022313657224, 4.892094137888, 0, 196, -9, 0.956097560976, 6.072279857636, 0.008394085913, 7.876470588235, -0.044877726371, 4.847766539656, -9), ('replace', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.943661971831, 0.022313657224, 4.892094137888, 0, 202, -3, 0.985365853659, 6.044649361406, -0.019236410317, 7.8611898017, -0.060158512907, 4.843149924648, -3), ('root', 15, 0.042134831461, 4.568842835358, 0.133435977377, 0.031746545051, 205, 0, 1.0, 6.067964294208, 0.004078522485, 7.943661971831, 0.022313657224, 4.892094137888, 0, 200, -5, 0.975609756098, 6.067544621821, 0.003658850097, 8.049853372434, 0.128505057827, 4.934679137258, -5), ('s', 5, 0.01404494382, 6.153805336079, 0.059908607, 0.014253212128, 205, 0, 1.0, 6.063201619417, -0.000684152306, 7.943661971831, 0.022313657224, 4.892094137888, 0, 203, -2, 0.990243902439, 6.042198655586, -0.021687116137, 7.948717948718, 0.027369634111, 4.890118022, -2), ('sdf', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 205, 0, 1.0, 6.062174780046, -0.001710991677, 7.943661971831, 0.022313657224, 4.892094137888, 0, 203, -2, 0.990243902439, 6.042903872357, -0.020981899366, 7.926136363636, 0.00478804903, 4.87859266643, -2), ('self_test', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.943661971831, 0.022313657224, 4.892094137888, 0, 204, -1, 0.99512195122, 6.044649361406, -0.019236410317, 7.946175637394, 0.024827322787, 4.8911019041, -1), ('set', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.923943661972, 0.002595347365, 4.892094137888, 0, 204, -1, 0.99512195122, 6.044649361406, -0.019236410317, 7.926345609065, 0.004997294458, 4.8911019041, -1), ('shutil', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 204, -1, 0.99512195122, 6.060793864566, -0.003091907158, 7.901408450704, -0.019939863903, 4.868230264045, -1, 203, -2, 0.990243902439, 6.044649361406, -0.019236410317, 7.903682719547, -0.01766559506, 4.867125914374, -2), ('sorted', 9, 0.025280898876, 5.305808429524, 0.092975717364, 0.022120404542, 205, 0, 1.0, 6.065792280089, 0.001906508366, 7.943661971831, 0.022313657224, 4.892094137888, 0, 201, -4, 0.980487804878, 6.046606141692, -0.017279630031, 7.953890489914, 0.032542175307, 4.888176260427, -4), ('str', 13, 0.036516853933, 4.775293712825, 0.120870106332, 0.028756924118, 205, 0, 1.0, 6.067360847171, 0.003475075448, 7.943661971831, 0.022313657224, 4.892094137888, 0, 201, -4, 0.980487804878, 6.05905587301, -0.004829898713, 8.026239067055, 0.104890752449, 4.935379061227, -4), ('subscribed', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 205, 0, 1.0, 6.060793864566, -0.003091907158, 7.923943661972, 0.002595347365, 4.892094137888, 0, 204, -1, 0.99512195122, 6.044649361406, -0.019236410317, 7.926345609065, 0.004997294458, 4.8911019041, -1), ('target', 3, 0.008426966292, 6.890770930245, 0.040249874513, 0.009576086447, 203, -2, 0.990243902439, 6.060793864566, -0.003091907158, 7.859154929577, -0.062193385029, 4.844366390202, -2, 201, -4, 0.980487804878, 6.044649361406, -0.019236410317, 7.818696883853, -0.102651430754, 4.819173934922, -4), ('tmp', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 204, -1, 0.99512195122, 6.062174780046, -0.001710991677, 7.901408450704, -0.019939863903, 4.868230264045, -1, 203, -2, 0.990243902439, 6.042903872357, -0.020981899366, 7.926136363636, 0.00478804903, 4.87859266643, -2), ('warnings', 13, 0.036516853933, 4.775293712825, 0.120870106332, 0.028756924118, 205, 0, 1.0, 6.067360847171, 0.003475075448, 7.923943661972, 0.002595347365, 4.892094137888, 0, 199, -6, 0.970731707317, 6.05905587301, -0.004829898713, 7.938775510204, 0.017427195597, 4.886270811861, -6), ('work', 4, 0.011235955056, 6.475733430966, 0.050434116514, 0.011999079885, 205, 0, 1.0, 6.062174780046, -0.001710991677, 7.943661971831, 0.022313657224, 4.892094137888, 0, 203, -2, 0.990243902439, 6.042903872357, -0.020981899366, 7.926136363636, 0.00478804903, 4.87859266643, -2)], (45, (194.256429463171, 195.078651685393, 186.078651685393, 197.078651685393), (196.834207240949, 197.078651685393, 195.078651685393, 198.078651685393)), ((0, 0, 0, 0, 0, 45), ([], [], [], [], [], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work']), [('errors', 23, 186.078651685393, 196.078651685393), ('append', 16, 193.078651685393, 196.078651685393), ('rel', 16, 188.078651685393, 197.078651685393), ('root', 15, 192.078651685393, 197.078651685393), ('str', 13, 193.078651685393, 197.078651685393), ('warnings', 13, 191.078651685393, 197.078651685393), ('REQUIRED', 11, 193.078651685393, 197.078651685393), ('ok', 9, 192.078651685393, 197.078651685393), ('sorted', 9, 193.078651685393, 197.078651685393), ('Path', 8, 194.078651685393, 195.078651685393)], [('_', 3, 195.078651685393, 197.078651685393), ('bool', 3, 196.078651685393, 197.078651685393), ('documented', 3, 196.078651685393, 197.078651685393), ('dst', 3, 195.078651685393, 196.078651685393), ('findall', 3, 196.078651685393, 197.078651685393), ('needle', 3, 193.078651685393, 196.078651685393), ('published', 3, 197.078651685393, 198.078651685393), ('read_text', 3, 194.078651685393, 197.078651685393), ('replace', 3, 194.078651685393, 197.078651685393), ('self_test', 3, 196.078651685393, 197.078651685393)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-lempel-ziv inventory")
 if any("identifier-lempel-ziv" in t for t in md_texts): p.append("md identifier-lempel-ziv anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lempel-ziv"]))
if __name__=="__main__": unittest.main()
