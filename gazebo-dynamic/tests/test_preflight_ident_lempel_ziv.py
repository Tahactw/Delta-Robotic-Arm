import ast,collections,math,os,unittest
# Distinct case-sensitively; Lempel-Ziv LZ78/LZ77/LZW profile.
# B_lz78 convention: complete phrase charged ceil(log2(max(dict size before adding,1)))
# + ceil(log2(max(V,1))) (0 literal charge if V<=1); incomplete charged index bits only.
# LZ77 bits: literal ceil(log2 V)+1, match ceil(log2 window)+ceil(log2 max_match)+1.
# LZW bits: per emitted code ceil(log2(code_bound)), code_bound=dictionary size at emission.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 399, 398, 1, 1, 399, 1.799498746867, 2.0, 0.74920157961, 1, 4, 0.555710306407, 5.272490492333, 4.801473160937, 6264, 8.724233983287, 1.979150180781, 1.293421140305, 6.782729805014, 0.037646002508, 7.236768802228, 8, 6.745083802506, 6.747869317826, 7.180860472394), [(520, 1.090529247911, -520), (520, 1.090529247911, -520), (1394.0, 1.286242299795, -1394.0), (1421.029829800603, 1.293421140305, -1421.029829800603), (1419.029829800603, 1.292887217042, -1419.029829800603)], [(1, 148), (2, 195), (3, 44), (4, 12)], (12, [('Check', 'FAIL', 'exc', 'visuals'), ('append', 'checks', 'Check', 'PASS'), ('append', 'checks', 'Check', 'WARN'), ('append', 'checks', 'Check', 'group'), ('append', 'checks', 'Check', 'name'), ('append', 'checks', 'Check', 'tool'), ('checks', 'Check', 'FAIL', 'group'), ('checks', 'Check', 'PASS', 'missing'), ('checks', 'Check', 'group', 'PASS'), ('checks', 'Check', 'rel', 'FAIL')]), ([('PASS',), ('WARN',), ('FAIL',), ('REQUIRED_FILES',), ('REQUIRED_MODULES',), ('TOOLS',), ('COLOUR_GROUPS',), ('COLOUR_MIN_COUNT',), ('dataclass',), ('Check',)], [('failed', 'counts'), ('asdict',), ('c', 'c'), ('checks', 'indent'), ('print',), ('render_text', 'root'), ('checks', 'strict'), ('args', 'failed'), ('__name__', 'SystemExit'), ('main',)]), [(1, 75), (2, 48), (3, 24), (4, 11), (5, 4), (6, 4), (8, 4), (11, 2), (13, 1)], ([(147, ()), (12, ('str',)), (11, ('root',)), (9, ('checks',)), (8, ('check',)), (7, ('FAIL',)), (7, ('Path',)), (7, ('checks', 'Check')), (6, ('name',)), (5, ('WARN',))], [(1, ('ArgumentParser',)), (1, ('COLOUR_GROUPS',)), (1, ('COLOUR_MIN_COUNT',)), (1, ('Check', 'FAIL')), (1, ('Check', 'FAIL', 'exc')), (1, ('ET',)), (1, ('EXPECTED_COLOUR',)), (1, ('FAIL', 'detail')), (1, ('FAIL', 'failed')), (1, ('FAIL', 'strict'))]), [(1, 1, 8.0, 0, 0.0), (2, 2, 8.5, 1, 2.0), (4, 4, 9.25, 2, 2.0), (8, 8, 10.125, 4, 2.0), (16, 15, 9.8125, 7, 1.875), (32, 25, 9.1875, 10, 1.666666666667), (64, 44, 8.515625, 19, 1.76), (128, 81, 8.4375, 37, 1.840909090909), (256, 150, 8.34765625, 69, 1.851851851852), (718, 399, 8.724233983287, 249, 2.66)], [(401, 8.782729805014, 5.298919016105, 2, 1.005012531328, 0.058495821727, 1.006704980843), (399, 8.724233983287, 5.272490492333, 0, 1.0, 0.0, 1.0), (399, 8.724233983287, 5.272490492333, 0, 1.0, 0.0, 1.0), (399, 8.724233983287, 5.272490492333, 0, 1.0, 0.0, 1.0), (383, 8.356545961003, 5.061062302165, -16, 0.959899749373, -0.367688022284, 0.95785440613), (363, 8.360413589365, 5.041792266703, -36, 0.90977443609, -0.363820393922, 0.958297726239), (342, 6.899721448468, 4.519277564857, -57, 0.857142857143, -1.824512534819, 0.790868454662), (295, 6.272980501393, 3.898207256236, -104, 0.739348370927, -2.451253481894, 0.719029374202), (373, 8.108635097493, 4.928919683309, -26, 0.934837092732, -0.615598885794, 0.929438058748), (399, 8.724233983287, 5.272490492333, 0, 1.0, 0.0, 1.0)], 0.6107434329284556, [(563, 735, 6, 5206, 7.25069637883), (359.0, 9.433560371853), (1436, 2.91410039937), (41, 6), (132, 8)], [(6.78859527121, -1.935638712077, 0.778130811738, 6.750906410946, 0.00582260844, -1.941461320517, 9), (6.776847977685, -1.947386005602, 0.776784298847, 6.739247754887, -0.005836047619, -1.941549957983, 9)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.701430040845, 0.026094220498, 5.016145891629, 5.54517744448, 4.675335820348, 4.677266592438, 4.977393190434, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.037646002508, 1.005581250524, -1.941504178273, 0.777458492976, 0.647800638229), (-6.707437799998, 0.005581250524, -8.686587980779, 0.004315106929, -115.419492064818), (0.491684999722, 1.072895313701, -1.487465181058, 0.829501915709, 8.460761711998), (1.254916197494, 1.186049014992, -0.724233983287, 0.916985951469, 21.594205480175), (0.0, 1.0, -1.979150180781, 0.773143386047, 0.0), (0.00278551532, 1.000412969713, -1.97636466546, 0.773462670849, 0.047932276526), (0.435776669888, 1.06460656126, -1.543373510893, 0.82309352158, 7.498708656262), (-0.424755749412, 0.937027357725, -2.403905930193, 0.72445650417, -7.30906410325), (0.117028987895, 1.017350264477, -1.862121192885, 0.786557628274, 2.013798225568), (-0.149010983907, 0.977908208664, -2.128161164688, 0.75606326369, -2.564134411302), (0.152263316386, 1.022573969552, -1.826886864395, 0.790596301303, 2.620099531505), (0.121880812774, 1.018069577242, -1.857269368007, 0.787113760181, 2.097286910775), (0.0, 1.0, -1.979150180781, 0.773143386047, 0.0), (0.118854667432, 1.017620932654, -1.860295513349, 0.786766893585, 2.045213948088), (-0.288570643003, 0.957217634139, -2.267720823784, 0.740066482842, -4.965633380939), (0.228275469108, 1.03384323691, -1.750874711673, 0.799309060827, 3.928092884478), (-0.15750412887, 0.976649047887, -2.136654309651, 0.755089751863, -2.71028179379), (0.092653593457, 1.013736462907, -1.886496587324, 0.783763641491, 1.594354060915), (-0.014538473218, 0.99784458227, -1.993688653999, 0.771476939085, -0.250173500568), (-0.146929002471, 0.978216875168, -2.126079183252, 0.756301907156, -2.528308325846), (0.212411400053, 1.031491291476, -1.766738780728, 0.79749066977, 3.655108945308), (0.172801912976, 1.025618942334, -1.806348267805, 0.79295050187, 2.973521278643), (0.158849406816, 1.023550397811, -1.820300773965, 0.791351220353, 2.733430915973), (0.19707867481, 1.029218121017, -1.782071505971, 0.795733183064, 3.391268204292), (0.170808028319, 1.025323336718, -1.808342152462, 0.792721956343, 2.939211135014), (0.290845648221, 1.043119649323, -1.688304532559, 0.80648105773, 5.004780959279), (-6.686970240576, 0.008615691611, -8.666120421357, 0.006661164985, -115.067292703047), (0.232103237456, 1.03441072702, -1.747046943324, 0.799747812052, 3.99395992518), (-6.722930859202, 0.003284309573, -8.702081039983, 0.002539242224, -115.686091782503), (-5.324541704921, 0.210604069449, -7.303691885702, 0.162827143369, -91.623048529806), (-0.719959631908, 0.893261573468, -2.699109812688, 0.690619277537, -12.388840194979), (-6.658682846018, 0.012809471167, -8.637833026799, 0.009903557912, -114.580532063726)], [(82.884477207213, 1.772681749895, -232.76488854732, 0.449621637784), (82.131415982723, 1.765661416482, -233.51794977181, 0.447841005808), (83.17769237595, 1.775415217214, -232.471673378582, 0.450314952335), (200.55717355848, 2.869672983902, -115.092192196052, 0.727861651987), (144.275553475717, 2.344993548647, -171.373812278816, 0.594782362935), (66.731415982723, 1.622096549461, -248.91794977181, 0.411427323181), (66.731415982723, 1.622096549461, -248.91794977181, 0.411427323181), (106.674312918656, 1.994459970698, -208.975052835877, 0.505873295402), (98.764746985081, 1.920723880994, -216.884618769452, 0.487170930233), (89.051457875514, 1.830172773243, -226.597907879019, 0.464203616798), (76.208520857169, 1.710445854724, -239.440844897364, 0.433836173124), (-81.114733810244, 0.243816495264, -396.764099564777, 0.06184142863), (-100.81228135932, 0.060188196918, -416.461647113853, 0.015266088047), (-107.027636942068, 0.002246203559, -422.677002696601, 0.000569725346)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.103015075377, 9.487840033823), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.180904522613, 8.487840033823), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.125628140704, 7.902877533102), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.118090452261, 7.487840033823), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.065326633166, 7.165911938936), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.037688442211, 6.902877533102), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.057788944724, 6.680485111765), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.025125628141, 6.487840033823), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.007537688442, 6.317915032381), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.070351758794, 6.165911938936), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.208542713568, 5.316421763366)], [('Check', 33, 0.045961002786, 4.443445914465, 0.14155814241, 0.030277641617, 398, -1, 0.997493734336, 6.748264499571, 0.003180697065, 8.712691771269, -0.011542212018, 5.265495209014, -1, 393, -6, 0.984962406015, 6.788085771794, 0.043001969288, 8.995620437956, 0.271386454669, 5.404444306415, -6), ('FAIL', 19, 0.026462395543, 5.239912520379, 0.096112230094, 0.020557289099, 399, 0, 1.0, 6.747130562041, 0.002046759535, 8.73640167364, 0.012167690353, 5.278725096474, 0, 392, -7, 0.982456140351, 6.747305510425, 0.002221707919, 8.79113018598, 0.066896202693, 5.299093374803, -7), ('Optional', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 399, 0, 1.0, 6.74308999687, -0.001993805636, 8.73640167364, 0.012167690353, 5.278725096474, 0, 398, -1, 0.997493734336, 6.734185324556, -0.01089847795, 8.737062937063, 0.012828953776, 5.277980662661, -1), ('PASS', 13, 0.018105849582, 5.787400315682, 0.072631981547, 0.015535136798, 399, 0, 1.0, 6.746341431773, 0.001257629266, 8.73640167364, 0.012167690353, 5.278725096474, 0, 393, -6, 0.984962406015, 6.736382627783, -0.008701174723, 8.740425531915, 0.016191548628, 5.274271521679, -6), ('Path', 12, 0.016713091922, 5.902877533102, 0.068382667174, 0.014626257835, 399, 0, 1.0, 6.746173559913, 0.001089757407, 8.73640167364, 0.012167690353, 5.278725096474, 0, 396, -3, 0.992481203008, 6.735083262681, -0.010000539825, 8.800283286119, 0.076049302832, 5.308152481325, -3), ('WARN', 14, 0.019498607242, 5.680485111765, 0.076774054808, 0.016421078134, 399, 0, 1.0, 6.746496363775, 0.001412561269, 8.73640167364, 0.012167690353, 5.278725096474, 0, 394, -5, 0.987468671679, 6.737846384011, -0.007237418495, 8.776988636364, 0.052754653077, 5.294056900203, -5), ('action', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732862933377, -0.012220869129, 8.701680672269, -0.022553311018, 5.25769325568, -3), ('add_argument', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 398, -1, 0.997493734336, 6.74428212096, -0.000801681546, 8.723849372385, -0.000384610902, 5.265495209014, -1, 395, -4, 0.989974937343, 6.732050926176, -0.01303287633, 8.70126227209, -0.022971711197, 5.250651494033, -4), ('allow_unbuilt', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.732862933377, -0.012220869129, 8.725490196078, 0.001256212792, 5.270970258851, -2), ('append', 22, 0.030640668524, 5.028408415186, 0.106795816915, 0.022842384166, 399, 0, 1.0, 6.747433012532, 0.002349210026, 8.73640167364, 0.012167690353, 5.278725096474, 0, 392, -7, 0.982456140351, 6.754449992292, 0.009366189786, 8.829022988506, 0.104789005219, 5.318439440191, -7), ('arg', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 398, -1, 0.997493734336, 6.734185324556, -0.01089847795, 8.737062937063, 0.012828953776, 5.277980662661, -1), ('args', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 399, 0, 1.0, 6.745024197634, -5.9604872e-05, 8.73640167364, 0.012167690353, 5.278725096474, 0, 395, -4, 0.989974937343, 6.731585511038, -0.013498291468, 8.714486638537, -0.00974734475, 5.2631698609, -4), ('argv', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('attrib', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('b', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 398, -1, 0.997493734336, 6.745024197634, -5.9604872e-05, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.731585511038, -0.013498291468, 8.738396624473, 0.014162641186, 5.27649434156, -3), ('base', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 399, 0, 1.0, 6.74308999687, -0.001993805636, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('bool', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732862933377, -0.012220869129, 8.701680672269, -0.022553311018, 5.25769325568, -3), ('c', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 398, -1, 0.997493734336, 6.744687273059, -0.000396529447, 8.712691771269, -0.011542212018, 5.265495209014, -1, 395, -4, 0.989974937343, 6.731647477201, -0.013436325305, 8.702247191011, -0.021986792276, 5.256902675887, -4), ('cand', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 399, 0, 1.0, 6.74377371374, -0.001310088766, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.732862933377, -0.012220869129, 8.725490196078, 0.001256212792, 5.270970258851, -2), ('candidates', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 399, 0, 1.0, 6.74377371374, -0.001310088766, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.732862933377, -0.012220869129, 8.725490196078, 0.001256212792, 5.270970258851, -2), ('check', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 397, -2, 0.994987468672, 6.745788837085, 0.000705034578, 8.688981868898, -0.035252114389, 5.252265321555, -2, 393, -6, 0.984962406015, 6.733029712319, -0.012054090187, 8.703389830508, -0.020844152778, 5.255323419749, -6), ('checks', 43, 0.059888579387, 4.061575279121, 0.168602488154, 0.03606211289, 400, 1, 1.002506265664, 6.748804313737, 0.003720511231, 8.760111576011, 0.035877592724, 5.291954983934, 1, 388, -11, 0.972431077694, 6.826936892481, 0.081853089975, 9.002962962963, 0.278728979676, 5.402537114773, -11), ('colour', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 398, -1, 0.997493734336, 6.745024197634, -5.9604872e-05, 8.712691771269, -0.011542212018, 5.265495209014, -1, 393, -6, 0.984962406015, 6.731585511038, -0.013498291468, 8.666666666667, -0.05756731662, 5.236520899579, -6), ('counts', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 398, -1, 0.997493734336, 6.745788837085, 0.000705034578, 8.712691771269, -0.011542212018, 5.265495209014, -1, 392, -7, 0.982456140351, 6.733029712319, -0.012054090187, 8.679378531073, -0.044855452213, 5.241951095526, -7), ('detail', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 397, -2, 0.994987468672, 6.745788837085, 0.000705034578, 8.688981868898, -0.035252114389, 5.252265321555, -2, 395, -4, 0.989974937343, 6.733029712319, -0.012054090187, 8.751412429379, 0.027178446092, 5.282068068196, -4), ('diffuse', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732862933377, -0.012220869129, 8.701680672269, -0.022553311018, 5.25769325568, -3), ('exc', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 399, 0, 1.0, 6.74377371374, -0.001310088766, 8.73640167364, 0.012167690353, 5.278725096474, 0, 398, -1, 0.997493734336, 6.732862933377, -0.012220869129, 8.749299719888, 0.025065736601, 5.284247262022, -1), ('expected', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 399, 0, 1.0, 6.74428212096, -0.000801681546, 8.73640167364, 0.012167690353, 5.278725096474, 0, 396, -3, 0.992481203008, 6.732050926176, -0.01303287633, 8.713884992987, -0.0103489903, 5.263944282625, -3), ('failed', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 398, -1, 0.997493734336, 6.74428212096, -0.000801681546, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732050926176, -0.01303287633, 8.713884992987, -0.0103489903, 5.263944282625, -3), ('found', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.734185324556, -0.01089847795, 8.68951048951, -0.034723493776, 5.251458146769, -3), ('g', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 399, 0, 1.0, 6.744687273059, -0.000396529447, 8.73640167364, 0.012167690353, 5.278725096474, 0, 396, -3, 0.992481203008, 6.731647477201, -0.013436325305, 8.726123595506, 0.001889612219, 5.270211290257, -3), ('get', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732862933377, -0.012220869129, 8.701680672269, -0.022553311018, 5.25769325568, -3), ('group', 13, 0.018105849582, 5.787400315682, 0.072631981547, 0.015535136798, 397, -2, 0.994987468672, 6.746341431773, 0.001257629266, 8.688981868898, -0.035252114389, 5.252265321555, -2, 392, -7, 0.982456140351, 6.736382627783, -0.008701174723, 8.716312056738, -0.007921926549, 5.260850983456, -7), ('help', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 398, -1, 0.997493734336, 6.74428212096, -0.000801681546, 8.723849372385, -0.000384610902, 5.265495209014, -1, 395, -4, 0.989974937343, 6.732050926176, -0.01303287633, 8.70126227209, -0.022971711197, 5.250651494033, -4), ('hint', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 396, -3, 0.992481203008, 6.74428212096, -0.000801681546, 8.665271966527, -0.05896201676, 5.239035434095, -3, 394, -5, 0.987468671679, 6.732050926176, -0.01303287633, 8.666199158485, -0.058034824802, 5.23735870544, -5), ('is_file', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 399, 0, 1.0, 6.745788837085, 0.000705034578, 8.73640167364, 0.012167690353, 5.278725096474, 0, 396, -3, 0.992481203008, 6.733029712319, -0.012054090187, 8.775423728814, 0.051189745527, 5.295440392419, -3), ('join', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.734185324556, -0.01089847795, 8.68951048951, -0.034723493776, 5.251458146769, -3), ('len', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 399, 0, 1.0, 6.74377371374, -0.001310088766, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.732862933377, -0.012220869129, 8.725490196078, 0.001256212792, 5.270970258851, -2), ('line', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.734185324556, -0.01089847795, 8.68951048951, -0.034723493776, 5.251458146769, -3), ('lines', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 398, -1, 0.997493734336, 6.744687273059, -0.000396529447, 8.712691771269, -0.011542212018, 5.265495209014, -1, 394, -5, 0.987468671679, 6.731647477201, -0.013436325305, 8.678370786517, -0.04586319677, 5.243594061518, -5), ('link', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 398, -1, 0.997493734336, 6.745024197634, -5.9604872e-05, 8.712691771269, -0.011542212018, 5.265495209014, -1, 394, -5, 0.987468671679, 6.731585511038, -0.013498291468, 8.690576652602, -0.033657330685, 5.249845380239, -5), ('list', 12, 0.016713091922, 5.902877533102, 0.068382667174, 0.014626257835, 401, 2, 1.005012531328, 6.746173559913, 0.001089757407, 8.783821478382, 0.059587495095, 5.305184871394, 2, 397, -2, 0.994987468672, 6.735083262681, -0.010000539825, 8.824362606232, 0.100128622945, 5.321556906783, -2), ('m', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 399, 0, 1.0, 6.74308999687, -0.001993805636, 8.73640167364, 0.012167690353, 5.278725096474, 0, 396, -3, 0.992481203008, 6.734185324556, -0.01089847795, 8.68951048951, -0.034723493776, 5.251458146769, -3), ('matched', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 399, 0, 1.0, 6.744687273059, -0.000396529447, 8.73640167364, 0.012167690353, 5.278725096474, 0, 395, -4, 0.989974937343, 6.731647477201, -0.013436325305, 8.702247191011, -0.021986792276, 5.256902675887, -4), ('minimum', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('missing', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732862933377, -0.012220869129, 8.701680672269, -0.022553311018, 5.25769325568, -3), ('model', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('name', 12, 0.016713091922, 5.902877533102, 0.068382667174, 0.014626257835, 399, 0, 1.0, 6.746173559913, 0.001089757407, 8.73640167364, 0.012167690353, 5.278725096474, 0, 394, -5, 0.987468671679, 6.735083262681, -0.010000539825, 8.752124645892, 0.027890662605, 5.281343630409, -5), ('ok', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 398, -1, 0.997493734336, 6.74428212096, -0.000801681546, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732050926176, -0.01303287633, 8.713884992987, -0.0103489903, 5.263944282625, -3), ('os', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 399, 0, 1.0, 6.74308999687, -0.001993805636, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('p', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732862933377, -0.012220869129, 8.701680672269, -0.022553311018, 5.25769325568, -3), ('parser', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 399, 0, 1.0, 6.745024197634, -5.9604872e-05, 8.73640167364, 0.012167690353, 5.278725096474, 0, 395, -4, 0.989974937343, 6.731585511038, -0.013498291468, 8.714486638537, -0.00974734475, 5.2631698609, -4), ('path', 10, 0.013927576602, 6.165911938936, 0.059524853427, 0.012731674411, 399, 0, 1.0, 6.745788837085, 0.000705034578, 8.73640167364, 0.012167690353, 5.278725096474, 0, 395, -4, 0.989974937343, 6.733029712319, -0.012054090187, 8.751412429379, 0.027178446092, 5.282068068196, -4), ('plugin', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 399, 0, 1.0, 6.74377371374, -0.001310088766, 8.73640167364, 0.012167690353, 5.278725096474, 0, 398, -1, 0.997493734336, 6.732862933377, -0.012220869129, 8.749299719888, 0.025065736601, 5.284247262022, -1), ('print', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.734185324556, -0.01089847795, 8.68951048951, -0.034723493776, 5.251458146769, -3), ('proc', 8, 0.011142061281, 6.487840033823, 0.050106161865, 0.01071712574, 399, 0, 1.0, 6.745312630125, 0.000228827618, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.731817504412, -0.013266298094, 8.774647887324, 0.050413904037, 5.296133887484, -2), ('r', 7, 0.009749303621, 6.680485111765, 0.045144729721, 0.009655933062, 399, 0, 1.0, 6.745024197634, -5.9604872e-05, 8.73640167364, 0.012167690353, 5.278725096474, 0, 396, -3, 0.992481203008, 6.731585511038, -0.013498291468, 8.738396624473, 0.014162641186, 5.27649434156, -3), ('readme', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 399, 0, 1.0, 6.74308999687, -0.001993805636, 8.73640167364, 0.012167690353, 5.278725096474, 0, 398, -1, 0.997493734336, 6.734185324556, -0.01089847795, 8.737062937063, 0.012828953776, 5.277980662661, -1), ('rel', 9, 0.012534818942, 6.317915032381, 0.054893043072, 0.011740984002, 399, 0, 1.0, 6.745564805114, 0.000481002608, 8.73640167364, 0.012167690353, 5.278725096474, 0, 394, -5, 0.987468671679, 6.732308038576, -0.01277576393, 8.71509167842, -0.009142304867, 5.262396157958, -5), ('returncode', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 400, 1, 1.002506265664, 6.74377371374, -0.001310088766, 8.760111576011, 0.035877592724, 5.291954983934, 1, 397, -2, 0.994987468672, 6.732862933377, -0.012220869129, 8.725490196078, 0.001256212792, 5.270970258851, -2), ('rgb', 8, 0.011142061281, 6.487840033823, 0.050106161865, 0.01071712574, 399, 0, 1.0, 6.745312630125, 0.000228827618, 8.73640167364, 0.012167690353, 5.278725096474, 0, 393, -6, 0.984962406015, 6.731817504412, -0.013266298094, 8.678873239437, -0.04536074385, 5.24277233698, -6), ('root', 23, 0.032033426184, 4.964278077766, 0.110226229975, 0.023576109655, 399, 0, 1.0, 6.74752450437, 0.002440701863, 8.73640167364, 0.012167690353, 5.278725096474, 0, 391, -8, 0.979949874687, 6.757046075386, 0.01196227288, 8.81726618705, 0.093032203763, 5.311337905807, -8), ('run', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 399, 0, 1.0, 6.74377371374, -0.001310088766, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.732862933377, -0.012220869129, 8.725490196078, 0.001256212792, 5.270970258851, -2), ('s', 6, 0.008356545961, 6.902877533102, 0.039983649859, 0.008552038056, 398, -1, 0.997493734336, 6.744687273059, -0.000396529447, 8.712691771269, -0.011542212018, 5.265495209014, -1, 395, -4, 0.989974937343, 6.731647477201, -0.013436325305, 8.702247191011, -0.021986792276, 5.256902675887, -4), ('shutil', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('spec', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 399, 0, 1.0, 6.74377371374, -0.001310088766, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.732862933377, -0.012220869129, 8.725490196078, 0.001256212792, 5.270970258851, -2), ('st_size', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 399, 0, 1.0, 6.74308999687, -0.001993805636, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('stat', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('status', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 397, -2, 0.994987468672, 6.74428212096, -0.000801681546, 8.688981868898, -0.035252114389, 5.252265321555, -2, 394, -5, 0.987468671679, 6.732050926176, -0.01303287633, 8.666199158485, -0.058034824802, 5.23735870544, -5), ('str', 21, 0.029247910864, 5.095522611044, 0.103302074872, 0.022095113344, 398, -1, 0.997493734336, 6.747337160717, 0.002253358211, 8.712691771269, -0.011542212018, 5.265495209014, -1, 390, -9, 0.977443609023, 6.751958449588, 0.006874647082, 8.767575322812, 0.043341339525, 5.284872008449, -9), ('strict', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.732862933377, -0.012220869129, 8.725490196078, 0.001256212792, 5.270970258851, -2), ('subprocess', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 398, -1, 0.997493734336, 6.732862933377, -0.012220869129, 8.749299719888, 0.025065736601, 5.284247262022, -1), ('tail', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 400, 1, 1.002506265664, 6.74308999687, -0.001993805636, 8.760111576011, 0.035877592724, 5.291954983934, 1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('text', 5, 0.006963788301, 7.165911938936, 0.03458935694, 0.007398261487, 399, 0, 1.0, 6.74428212096, -0.000801681546, 8.73640167364, 0.012167690353, 5.278725096474, 0, 396, -3, 0.992481203008, 6.732050926176, -0.01303287633, 8.713884992987, -0.0103489903, 5.263944282625, -3), ('tool', 4, 0.005571030641, 7.487840033823, 0.028914625114, 0.006184502296, 398, -1, 0.997493734336, 6.74377371374, -0.001310088766, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.732862933377, -0.012220869129, 8.701680672269, -0.022553311018, 5.25769325568, -3), ('tuple', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 398, -1, 0.997493734336, 6.734185324556, -0.01089847795, 8.737062937063, 0.012828953776, 5.277980662661, -1), ('validator', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 399, 0, 1.0, 6.74308999687, -0.001993805636, 8.73640167364, 0.012167690353, 5.278725096474, 0, 399, 0, 1.0, 6.734185324556, -0.01089847795, 8.760839160839, 0.036605177552, 5.291241920608, 0), ('visual', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.734185324556, -0.01089847795, 8.68951048951, -0.034723493776, 5.251458146769, -3), ('visuals', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('w', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('which', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 399, 0, 1.0, 6.74308999687, -0.001993805636, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.734185324556, -0.01089847795, 8.713286713287, -0.01094727, 5.264719404715, -2), ('world', 8, 0.011142061281, 6.487840033823, 0.050106161865, 0.01071712574, 399, 0, 1.0, 6.745312630125, 0.000228827618, 8.73640167364, 0.012167690353, 5.278725096474, 0, 397, -2, 0.994987468672, 6.731817504412, -0.013266298094, 8.774647887324, 0.050413904037, 5.296133887484, -2), ('wrong', 3, 0.004178272981, 7.902877533102, 0.022887983066, 0.004895473597, 398, -1, 0.997493734336, 6.74308999687, -0.001993805636, 8.712691771269, -0.011542212018, 5.265495209014, -1, 396, -3, 0.992481203008, 6.734185324556, -0.01089847795, 8.68951048951, -0.034723493776, 5.251458146769, -3)], (83, (386.890223848038, 387.275766016713, 379.275766016713, 390.275766016713), (389.733597342014, 389.275766016713, 387.275766016713, 392.275766016713)), ((0, 0, 0, 0, 0, 83), ([], [], [], [], [], ['Check', 'FAIL', 'Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'append', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'checks', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'root', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'str', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong']), [('checks', 43, 379.275766016713, 391.275766016713), ('Check', 33, 384.275766016713, 389.275766016713), ('root', 23, 382.275766016713, 390.275766016713), ('append', 22, 383.275766016713, 390.275766016713), ('str', 21, 381.275766016713, 389.275766016713), ('FAIL', 19, 383.275766016713, 390.275766016713), ('WARN', 14, 385.275766016713, 390.275766016713), ('PASS', 13, 384.275766016713, 390.275766016713), ('group', 13, 383.275766016713, 388.275766016713), ('Path', 12, 387.275766016713, 390.275766016713)], [('Optional', 3, 389.275766016713, 390.275766016713), ('arg', 3, 389.275766016713, 389.275766016713), ('argv', 3, 388.275766016713, 389.275766016713), ('attrib', 3, 388.275766016713, 389.275766016713), ('base', 3, 388.275766016713, 390.275766016713), ('found', 3, 387.275766016713, 389.275766016713), ('join', 3, 387.275766016713, 389.275766016713), ('line', 3, 387.275766016713, 389.275766016713), ('m', 3, 387.275766016713, 390.275766016713), ('minimum', 3, 388.275766016713, 389.275766016713)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-lempel-ziv inventory")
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
