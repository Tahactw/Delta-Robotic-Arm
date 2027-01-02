import ast,collections,math,os,unittest
# Distinct case-sensitively; Lempel-Ziv LZ78/LZ77/LZW profile.
# B_lz78 convention: complete phrase charged ceil(log2(max(dict size before adding,1)))
# + ceil(log2(max(V,1))) (0 literal charge if V<=1); incomplete charged index bits only.
# LZ77 bits: literal ceil(log2 V)+1, match ceil(log2 window)+ceil(log2 max_match)+1.
# LZW bits: per emitted code ceil(log2(code_bound)), code_bound=dictionary size at emission.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 280, 280, 0, 0, 281, 1.682142857143, 2.0, 0.67270964413, 1, 4, 0.594479830149, 5.27873314202, 4.832694787144, 4249, 9.021231422505, 2.340692306476, 1.350374762549, 6.700636942675, 0.020097826646, 7.04033970276, 8, 6.680539116029, 6.68478540053, 7.191654449807), [(481, 1.127653927813, -481), (481, 1.127653927813, -481), (1093.0, 1.346324461343, -1093.0), (1102.466076350301, 1.350374762549, -1102.466076350301), (1100.466076350301, 1.349516982518, -1100.466076350301)], [(1, 120), (2, 131), (3, 27), (4, 2)], (2, [('path', 'os', 'out_dir', 'args'), ('x', 'x', 'r', 'stats')]), ([('insert',), ('path',), ('sys',), ('dirname',), ('path', 'os'), ('__file__',), ('KP',), ('KD',), ('KI_PID',), ('DAMPING',)], [('fig', 'tight_layout'), ('fig', 'savefig'), ('fig', 'join'), ('path', 'os', 'out_dir', 'args'), ('dpi',), ('print',), ('dumps',), ('json', 'out'), ('indent', '__name__'), ('main',)]), [(1, 82), (2, 34), (3, 14), (4, 5), (5, 8), (6, 2), (8, 2)], ([(120, ()), (7, ('p',)), (6, ('rows',)), (6, ('x',)), (5, ('axes', 'col')), (5, ('r',)), (4, ('path',)), (3, ('Q_STEP',)), (3, ('_',)), (3, ('_', '_'))], [(1, ('DAMPING',)), (1, ('DT',)), (1, ('FRICTION',)), (1, ('KP',)), (1, ('KP', 'KD')), (1, ('Q_START',)), (1, ('Q_STEP', 'settling')), (1, ('TORQUE_CAP_NM',)), (1, ('add_argument',)), (1, ('ax',))]), [(1, 1, 8.0, 0, 0.0), (2, 2, 8.5, 1, 2.0), (4, 4, 9.25, 2, 2.0), (8, 7, 8.75, 3, 1.75), (16, 15, 10.3125, 8, 2.142857142857), (32, 27, 10.0, 12, 1.8), (64, 46, 9.078125, 19, 1.703703703704), (128, 88, 9.2578125, 42, 1.913043478261), (256, 158, 8.84765625, 70, 1.795454545455), (471, 280, 9.021231422505, 122, 1.772151898734)], [(282, 9.093418259023, 5.316438378749, 2, 1.007142857143, 0.072186836518, 1.008001882796), (280, 9.021231422505, 5.27873314202, 0, 1.0, 0.0, 1.0), (280, 9.021231422505, 5.27873314202, 0, 1.0, 0.0, 1.0), (280, 9.021231422505, 5.27873314202, 0, 1.0, 0.0, 1.0), (256, 7.611464968153, 4.826270301276, -24, 0.914285714286, -1.409766454352, 0.843727935985), (238, 7.91169451074, 4.947904370455, -42, 0.85, -1.109536911765, 0.877008264194), (231, 6.312101910828, 4.354954842167, -49, 0.825, -2.709129511677, 0.699694045658), (229, 7.237791932059, 4.317249605438, -51, 0.817857142857, -1.783439490446, 0.802306425041), (271, 8.696390658174, 5.109059576741, -9, 0.967857142857, -0.324840764331, 0.963991527418), (282, 9.093418259023, 5.316438378749, 2, 1.007142857143, 0.072186836518, 1.008001882796)], 0.589523980963135, [(393, 539, 5, 3454, 7.333333333333), (235.5, 9.368506623743), (942, 2.936606486084), (52, 6), (95, 7)], [(6.709745762712, -2.311485659793, 0.743772712223, 6.688257907587, 0.007718791557, -2.319204451351, 9), (6.693617021277, -2.327614401229, 0.741984847499, 6.672793995676, -0.007745120353, -2.319869280875, 9)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.644527604771, 0.013930751875, 4.879991615152, 5.54517744448, 4.630596852896, 4.633540153026, 4.984875005445, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.020097826646, 1.003008413887, -2.32059447983, 0.74276300306, 0.321008124136), (-6.660441289383, 0.003008413887, -9.001133595859, 0.002227836279, -106.382436363733), (0.359800586731, 1.053858016618, -1.980891719745, 0.780418922099, 5.746835886469), (1.319460883971, 1.197508144336, -1.021231422505, 0.886796893387, 21.074799315058), (0.0, 1.0, -2.340692306476, 0.74053516678, 0.0), (0.004246284501, 1.000635620034, -2.336446021975, 0.741005865768, 0.067822847029), (0.511115333778, 1.076508096862, -1.829576972698, 0.79719210305, 8.163677466366), (-0.68696923549, 0.897168593199, -3.027661541966, 0.664384893795, -10.972465307198), (0.293366919456, 1.043913659416, -2.04732538702, 0.77305477588, 4.685738719751), (-0.194147930854, 0.97093828395, -2.53484023733, 0.719013944038, -3.100985205304), (0.184701840492, 1.027647744783, -2.155990465984, 0.761009294074, 2.950109600651), (0.094970887194, 1.014216051361, -2.245721419282, 0.751062652746, 1.516901647258), (0.0, 1.0, -2.340692306476, 0.74053516678, 0.0), (0.167156380737, 1.025021390914, -2.173535925739, 0.759064386674, 2.669868596382), (-0.528159700629, 0.920940557123, -2.868852007105, 0.681988869064, -8.435914874227), (0.369726898004, 1.055343871442, -1.970965408472, 0.781519249849, 5.905381714205), (-0.201175666464, 0.969886312621, -2.54186797294, 0.718234922275, -3.213234169575), (0.047923549253, 1.007173605067, -2.292768757223, 0.745847473605, 0.765448370049), (-0.054750609422, 0.991804462414, -2.395442915898, 0.734466082987, -0.874492089886), (-0.187221477956, 0.971975094419, -2.527913784432, 0.719781738652, -2.990353956927), (0.234595678216, 1.035116279411, -2.10609662826, 0.766540006611, 3.747027970772), (0.223602416104, 1.033470714297, -2.117089890372, 0.765321407775, 3.57144050498), (0.202547144894, 1.030318981953, -2.138145161582, 0.762987439137, 3.235139807732), (0.309166334236, 1.0462786504, -2.03152597224, 0.774806134873, 4.938091403963), (0.258236513792, 1.038655041054, -2.082455792684, 0.769160584054, 4.124626027272), (0.325021341142, 1.048651962888, -2.015670965334, 0.776563656231, 5.191332021197), (-6.61793064872, 0.009371768688, -8.958622955196, 0.006940124289, -105.703444487869), (0.32299278514, 1.048348311346, -2.017699521336, 0.776338791586, 5.158931355778), (-6.660801648883, 0.002954472207, -9.001493955359, 0.002187890569, -106.388192126743), (-5.257581542286, 0.21300041045, -7.598273848762, 0.157734294477, -83.975567015498), (-0.488853417947, 0.926824256328, -2.829545724423, 0.686345955236, -7.808103902784), (-6.625404273702, 0.00825305284, -8.966096580178, 0.006111675862, -105.822815322258)], [(86.674731810364, 1.844986645807, -330.340564613098, 0.364229092845), (84.606549992182, 1.824824068076, -332.408746431279, 0.360248686042), (105.071742243639, 2.024337972477, -311.943554179823, 0.399635837475), (161.065836104842, 2.570220960155, -255.949460318619, 0.507401639387), (116.089876458517, 2.131753087342, -300.925419964944, 0.420841253749), (74.424731810364, 1.725562146938, -342.590564613098, 0.340652837166), (74.424731810364, 1.725562146938, -342.590564613098, 0.340652837166), (96.314328413336, 1.938962482021, -320.700968010125, 0.382781386246), (116.297198720966, 2.133774259366, -300.718097702495, 0.421240264579), (69.24632439307, 1.675078170549, -347.768972030391, 0.330686514122), (62.66816856454, 1.610948132728, -354.347127858921, 0.318026246064), (-78.854168893791, 0.231255542535, -495.869465317252, 0.045653445061), (-95.80186572915, 0.066033485264, -512.817162152611, 0.013036038223), (-102.263166278808, 0.003042662392, -519.27846270227, 0.000600668935)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.185714285714, 8.879583249613), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.167857142857, 7.879583249613), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.135714285714, 7.294620748892), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.110714285714, 6.879583249613), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.025, 6.557655154725), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.107142857143, 6.294620748892), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.046428571429, 6.072228327555), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.078571428571, 5.879583249613), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.046428571429, 5.70965824817), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.096428571429, 4.879257629481)], [('DT', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 279, -1, 0.996428571429, 6.68109215425, 0.000553038221, 9.004255319149, -0.016976103356, 5.269251549131, -1, 277, -3, 0.989285714286, 6.667022364246, -0.013516751783, 9.027956989247, 0.006725566742, 5.278539941851, -3), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 280, 0, 1.0, 6.678655458446, -0.001883657583, 9.040425531915, 0.01919410941, 5.2881377554, 0, 279, -1, 0.996428571429, 6.667384165276, -0.013154950753, 9.042735042735, 0.02150362023, 5.288102044367, -1), ('KD', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('KI_PID', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('KP', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('Q_START', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 280, 0, 1.0, 6.679698490352, -0.000840625677, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.66652973132, -0.014009384709, 9.025695931478, 0.004464508972, 5.27859419623, -2), ('Q_STEP', 5, 0.010615711253, 6.557655154725, 0.04825286817, 0.010420442483, 280, 0, 1.0, 6.680474081792, -6.5034237e-05, 9.040425531915, 0.01919410941, 5.2881377554, 0, 279, -1, 0.996428571429, 6.666460508509, -0.01407860752, 9.081545064378, 0.060313641872, 5.307098571585, -1), ('T_END', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 280, 0, 1.0, 6.678655458446, -0.001883657583, 9.040425531915, 0.01919410941, 5.2881377554, 0, 279, -1, 0.996428571429, 6.667384165276, -0.013154950753, 9.042735042735, 0.02150362023, 5.288102044367, -1), ('_', 15, 0.031847133758, 4.972692654004, 0.109770952004, 0.023705573059, 280, 0, 1.0, 6.684071421262, 0.003532305233, 9.040425531915, 0.01919410941, 5.2881377554, 0, 275, -5, 0.982142857143, 6.690025040516, 0.009485924487, 9.131578947368, 0.110347524863, 5.326852530472, -5), ('abs', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('ap', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 280, 0, 1.0, 6.679698490352, -0.000840625677, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.66652973132, -0.014009384709, 9.025695931478, 0.004464508972, 5.27859419623, -2), ('args', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 279, -1, 0.996428571429, 6.68109215425, 0.000553038221, 9.004255319149, -0.016976103356, 5.269251549131, -1, 276, -4, 0.985714285714, 6.667022364246, -0.013516751783, 8.991397849462, -0.029833573043, 5.259483840978, -4), ('ax', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 280, 0, 1.0, 6.678655458446, -0.001883657583, 9.040425531915, 0.01919410941, 5.2881377554, 0, 279, -1, 0.996428571429, 6.667384165276, -0.013154950753, 9.042735042735, 0.02150362023, 5.288102044367, -1), ('axes', 9, 0.019108280255, 5.70965824817, 0.075623570382, 0.016331279268, 279, -1, 0.996428571429, 6.682430857406, 0.001891741376, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.671618171492, -0.008920944537, 9.123376623377, 0.102145200871, 5.326377128817, -2), ('bench', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 278, -2, 0.992857142857, 6.679698490352, -0.000840625677, 8.968085106383, -0.053146316122, 5.250365342862, -2, 276, -4, 0.985714285714, 6.66652973132, -0.014009384709, 8.952890792291, -0.068340630214, 5.240618698415, -4), ('c', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 280, 0, 1.0, 6.678655458446, -0.001883657583, 9.040425531915, 0.01919410941, 5.2881377554, 0, 279, -1, 0.996428571429, 6.667384165276, -0.013154950753, 9.042735042735, 0.02150362023, 5.288102044367, -1), ('col', 9, 0.019108280255, 5.70965824817, 0.075623570382, 0.016331279268, 280, 0, 1.0, 6.682430857406, 0.001891741376, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.671618171492, -0.008920944537, 9.123376623377, 0.102145200871, 5.326377128817, -2), ('ctl', 5, 0.010615711253, 6.557655154725, 0.04825286817, 0.010420442483, 279, -1, 0.996428571429, 6.680474081792, -6.5034237e-05, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.666460508509, -0.01407860752, 9.045064377682, 0.023832955177, 5.288076712905, -2), ('default', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 280, 0, 1.0, 6.678655458446, -0.001883657583, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('e', 7, 0.014861995754, 6.072228327555, 0.062553366486, 0.013508704919, 280, 0, 1.0, 6.681606143442, 0.001067027413, 9.040425531915, 0.01919410941, 5.2881377554, 0, 276, -4, 0.985714285714, 6.668113963956, -0.012425152073, 9.010775862069, -0.010455560436, 5.268971453998, -4), ('err', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('f', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 280, 0, 1.0, 6.68109215425, 0.000553038221, 9.040425531915, 0.01919410941, 5.2881377554, 0, 276, -4, 0.985714285714, 6.667022364246, -0.013516751783, 8.991397849462, -0.029833573043, 5.259483840978, -4), ('fig', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 280, 0, 1.0, 6.679698490352, -0.000840625677, 9.040425531915, 0.01919410941, 5.2881377554, 0, 279, -1, 0.996428571429, 6.66652973132, -0.014009384709, 9.062098501071, 0.040867078565, 5.297581945137, -1), ('float', 7, 0.014861995754, 6.072228327555, 0.062553366486, 0.013508704919, 280, 0, 1.0, 6.681606143442, 0.001067027413, 9.040425531915, 0.01919410941, 5.2881377554, 0, 277, -3, 0.989285714286, 6.668113963956, -0.012425152073, 9.047413793103, 0.026182370598, 5.288061930281, -3), ('gazebo', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 278, -2, 0.992857142857, 6.678655458446, -0.001883657583, 8.968085106383, -0.053146316122, 5.250365342862, -2, 276, -4, 0.985714285714, 6.667384165276, -0.013154950753, 8.933760683761, -0.087470738745, 5.231240732062, -4), ('inertia', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 280, 0, 1.0, 6.679698490352, -0.000840625677, 9.040425531915, 0.01919410941, 5.2881377554, 0, 276, -4, 0.985714285714, 6.66652973132, -0.014009384709, 8.952890792291, -0.068340630214, 5.240618698415, -4), ('join', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 278, -2, 0.992857142857, 6.678655458446, -0.001883657583, 8.968085106383, -0.053146316122, 5.250365342862, -2, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('k', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 279, -1, 0.996428571429, 6.679698490352, -0.000840625677, 9.004255319149, -0.016976103356, 5.269251549131, -1, 277, -3, 0.989285714286, 6.66652973132, -0.014009384709, 8.989293361884, -0.031938060621, 5.259606447322, -3), ('key', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('ki', 8, 0.016985138004, 5.879583249613, 0.069221512566, 0.014948723624, 279, -1, 0.996428571429, 6.682046156411, 0.001507040382, 9.004255319149, -0.016976103356, 5.269251549131, -1, 275, -5, 0.982142857143, 6.669663659895, -0.010875456134, 8.993520518359, -0.027710904147, 5.259371069971, -5), ('label', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 280, 0, 1.0, 6.679698490352, -0.000840625677, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.66652973132, -0.014009384709, 9.025695931478, 0.004464508972, 5.27859419623, -2), ('len', 8, 0.016985138004, 5.879583249613, 0.069221512566, 0.014948723624, 279, -1, 0.996428571429, 6.682046156411, 0.001507040382, 9.004255319149, -0.016976103356, 5.269251549131, -1, 277, -3, 0.989285714286, 6.669663659895, -0.010875456134, 9.066954643629, 0.045723221123, 5.297621041389, -3), ('math', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 280, 0, 1.0, 6.68109215425, 0.000553038221, 9.040425531915, 0.01919410941, 5.2881377554, 0, 277, -3, 0.989285714286, 6.667022364246, -0.013516751783, 9.027956989247, 0.006725566742, 5.278539941851, -3), ('max', 8, 0.016985138004, 5.879583249613, 0.069221512566, 0.014948723624, 280, 0, 1.0, 6.682046156411, 0.001507040382, 9.040425531915, 0.01919410941, 5.2881377554, 0, 277, -3, 0.989285714286, 6.669663659895, -0.010875456134, 9.049676025918, 0.028444603413, 5.297621041389, -3), ('name', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 278, -2, 0.992857142857, 6.68109215425, 0.000553038221, 8.968085106383, -0.053146316122, 5.250365342862, -2, 275, -5, 0.982142857143, 6.667022364246, -0.013516751783, 8.954838709677, -0.066392712828, 5.240427740105, -5), ('open', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 276, -4, 0.985714285714, 6.667384165276, -0.013154950753, 8.933760683761, -0.087470738745, 5.231240732062, -4), ('os', 5, 0.010615711253, 6.557655154725, 0.04825286817, 0.010420442483, 279, -1, 0.996428571429, 6.680474081792, -6.5034237e-05, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.666460508509, -0.01407860752, 9.045064377682, 0.023832955177, 5.288076712905, -2), ('out', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 280, 0, 1.0, 6.678655458446, -0.001883657583, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('out_dir', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 279, -1, 0.996428571429, 6.679698490352, -0.000840625677, 9.004255319149, -0.016976103356, 5.269251549131, -1, 277, -3, 0.989285714286, 6.66652973132, -0.014009384709, 8.989293361884, -0.031938060621, 5.259606447322, -3), ('p', 12, 0.025477707006, 5.294620748892, 0.093501947624, 0.020192202127, 280, 0, 1.0, 6.683359532279, 0.00282041625, 9.040425531915, 0.01919410941, 5.2881377554, 0, 275, -5, 0.982142857143, 6.679539369755, -0.000999746274, 9.071895424837, 0.050664002331, 5.297704454115, -5), ('path', 9, 0.019108280255, 5.70965824817, 0.075623570382, 0.016331279268, 280, 0, 1.0, 6.682430857406, 0.001891741376, 9.040425531915, 0.01919410941, 5.2881377554, 0, 273, -7, 0.975, 6.671618171492, -0.008920944537, 8.939393939394, -0.081837483111, 5.230578979019, -7), ('payload', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 278, -2, 0.992857142857, 6.68109215425, 0.000553038221, 8.968085106383, -0.053146316122, 5.250365342862, -2, 276, -4, 0.985714285714, 6.667022364246, -0.013516751783, 8.991397849462, -0.029833573043, 5.259483840978, -4), ('payload_kg', 5, 0.010615711253, 6.557655154725, 0.04825286817, 0.010420442483, 280, 0, 1.0, 6.680474081792, -6.5034237e-05, 9.040425531915, 0.01919410941, 5.2881377554, 0, 277, -3, 0.989285714286, 6.666460508509, -0.01407860752, 9.008583690987, -0.012647731518, 5.269054854226, -3), ('plant_coeffs', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 280, 0, 1.0, 6.678655458446, -0.001883657583, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('q', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 280, 0, 1.0, 6.68109215425, 0.000553038221, 9.040425531915, 0.01919410941, 5.2881377554, 0, 275, -5, 0.982142857143, 6.667022364246, -0.013516751783, 8.954838709677, -0.066392712828, 5.240427740105, -5), ('qd', 6, 0.012738853503, 6.294620748892, 0.055580874201, 0.012002961166, 279, -1, 0.996428571429, 6.68109215425, 0.000553038221, 9.004255319149, -0.016976103356, 5.269251549131, -1, 277, -3, 0.989285714286, 6.667022364246, -0.013516751783, 9.027956989247, 0.006725566742, 5.278539941851, -3), ('qdes', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('qq', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 280, 0, 1.0, 6.679698490352, -0.000840625677, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.66652973132, -0.014009384709, 9.025695931478, 0.004464508972, 5.27859419623, -2), ('r', 18, 0.03821656051, 4.70965824817, 0.124757439597, 0.026941978229, 280, 0, 1.0, 6.684648850409, 0.00410973438, 9.040425531915, 0.01919410941, 5.2881377554, 0, 272, -8, 0.971428571429, 6.70263625353, 0.022097137501, 9.079470198675, 0.05823877617, 5.297915870403, -8), ('rows', 18, 0.03821656051, 4.70965824817, 0.124757439597, 0.026941978229, 279, -1, 0.996428571429, 6.684648850409, 0.00410973438, 9.004255319149, -0.016976103356, 5.269251549131, -1, 272, -8, 0.971428571429, 6.70263625353, 0.022097137501, 9.079470198675, 0.05823877617, 5.297915870403, -8), ('run_step', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 278, -2, 0.992857142857, 6.678655458446, -0.001883657583, 8.968085106383, -0.053146316122, 5.250365342862, -2, 276, -4, 0.985714285714, 6.667384165276, -0.013154950753, 8.933760683761, -0.087470738745, 5.231240732062, -4), ('series', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 278, -2, 0.992857142857, 6.678655458446, -0.001883657583, 8.968085106383, -0.053146316122, 5.250365342862, -2, 276, -4, 0.985714285714, 6.667384165276, -0.013154950753, 8.933760683761, -0.087470738745, 5.231240732062, -4), ('sqrt', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 277, -3, 0.989285714286, 6.667384165276, -0.013154950753, 8.970085470085, -0.05114595242, 5.25019450283, -3), ('ss', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 280, 0, 1.0, 6.678655458446, -0.001883657583, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('stats', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 279, -1, 0.996428571429, 6.679698490352, -0.000840625677, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.66652973132, -0.014009384709, 9.025695931478, 0.004464508972, 5.27859419623, -2), ('sum', 7, 0.014861995754, 6.072228327555, 0.062553366486, 0.013508704919, 280, 0, 1.0, 6.681606143442, 0.001067027413, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.668113963956, -0.012425152073, 9.084051724138, 0.062820301633, 5.307152406564, -2), ('t', 9, 0.019108280255, 5.70965824817, 0.075623570382, 0.016331279268, 280, 0, 1.0, 6.682430857406, 0.001891741376, 9.040425531915, 0.01919410941, 5.2881377554, 0, 277, -3, 0.989285714286, 6.671618171492, -0.008920944537, 9.08658008658, 0.065348664075, 5.307217498858, -3), ('tau', 8, 0.016985138004, 5.879583249613, 0.069221512566, 0.014948723624, 279, -1, 0.996428571429, 6.682046156411, 0.001507040382, 9.004255319149, -0.016976103356, 5.269251549131, -1, 274, -6, 0.978571428571, 6.669663659895, -0.010875456134, 8.956803455724, -0.064427966782, 5.240246084262, -6), ('taus', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 280, 0, 1.0, 6.679698490352, -0.000840625677, 9.040425531915, 0.01919410941, 5.2881377554, 0, 278, -2, 0.992857142857, 6.66652973132, -0.014009384709, 9.025695931478, 0.004464508972, 5.27859419623, -2), ('tip', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 278, -2, 0.992857142857, 6.667384165276, -0.013154950753, 9.00641025641, -0.014821166095, 5.269148273599, -2), ('track', 4, 0.008492569002, 6.879583249613, 0.040497356543, 0.00874560188, 280, 0, 1.0, 6.679698490352, -0.000840625677, 9.040425531915, 0.01919410941, 5.2881377554, 0, 279, -1, 0.996428571429, 6.66652973132, -0.014009384709, 9.044967880086, 0.02373645758, 5.297581945137, -1), ('w', 3, 0.006369426752, 7.294620748892, 0.032205387295, 0.006954910634, 279, -1, 0.996428571429, 6.678655458446, -0.001883657583, 9.004255319149, -0.016976103356, 5.269251549131, -1, 277, -3, 0.989285714286, 6.667384165276, -0.013154950753, 8.970085470085, -0.05114595242, 5.25019450283, -3), ('x', 18, 0.03821656051, 4.70965824817, 0.124757439597, 0.026941978229, 279, -1, 0.996428571429, 6.684648850409, 0.00410973438, 9.004255319149, -0.016976103356, 5.269251549131, -1, 273, -7, 0.975, 6.70263625353, 0.022097137501, 9.116997792494, 0.095766369989, 5.31739350228, -7)], (63, (267.931149529876, 267.978768577495, 262.978768577495, 269.978768577495), (270.359720958447, 269.978768577495, 268.978768577495, 270.978768577495)), ((0, 0, 0, 0, 0, 63), ([], [], [], [], [], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', '_', 'abs', 'ap', 'args', 'ax', 'axes', 'bench', 'c', 'col', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'ki', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'r', 'rows', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 't', 'tau', 'taus', 'tip', 'track', 'w', 'x']), [('r', 18, 262.978768577495, 270.978768577495), ('rows', 18, 262.978768577495, 269.978768577495), ('x', 18, 263.978768577495, 269.978768577495), ('_', 15, 265.978768577495, 270.978768577495), ('p', 12, 265.978768577495, 270.978768577495), ('axes', 9, 268.978768577495, 269.978768577495), ('col', 9, 268.978768577495, 270.978768577495), ('path', 9, 263.978768577495, 270.978768577495), ('t', 9, 267.978768577495, 270.978768577495), ('ki', 8, 265.978768577495, 269.978768577495)], [('INTEGRAL_CLAMP', 3, 269.978768577495, 270.978768577495), ('KD', 3, 268.978768577495, 269.978768577495), ('KI_PID', 3, 268.978768577495, 269.978768577495), ('KP', 3, 268.978768577495, 269.978768577495), ('T_END', 3, 269.978768577495, 270.978768577495), ('abs', 3, 268.978768577495, 269.978768577495), ('ax', 3, 269.978768577495, 270.978768577495), ('c', 3, 269.978768577495, 270.978768577495), ('default', 3, 268.978768577495, 270.978768577495), ('err', 3, 268.978768577495, 269.978768577495)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-lempel-ziv inventory")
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
