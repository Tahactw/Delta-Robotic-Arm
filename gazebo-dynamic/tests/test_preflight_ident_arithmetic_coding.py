import ast,collections,math,os,unittest
# Distinct case-sensitively; arithmetic-coding ideal interval/cross-entropy/adaptive-regret.
# Hapax-removed model: hapax q=Perks floor 1/(V*(N+1)), others p_i/(1-V1/N), then renormalized by total.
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
 totals=(N*Lhuff,sum(freq[v]*sh[v] for v in freq),N*fixed,8*N)
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  Lideal,Hbits,-Lideal,-Lideal/math.log2(10),
  -Hbits,-Hbits/math.log2(10),
  Lterm,Lterm/N if N else 0.0,(Lterm/N-Hbits) if N else 0.0,
  Hbits/(Lterm/N) if N and Lterm else 0.0,
  (Lterm/N)/Hbits if N and Hbits else 0.0,
  Lint,Lint/N if N else 0.0,(Lint/N-Hbits) if N else 0.0,
  Hbits/(Lint/N) if N and Lint else 0.0,
  (Lint/N)/Hbits if N and Hbits else 0.0,
  Lhuff,Lhuff-Hbits,sum(ps[v]*sh[v] for v in freq),fixed))
 comp_rows=[]
 for Lx in (Lideal,Lterm,Lint):
  for Tx in totals:
   comp_rows.append(tuple(r12(v) for v in (Lx-Tx,Lx/Tx if Tx else 0.0,Tx-Lx)))
 top10=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))[:10]
 bot10=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))[:10]
 def irow(vf):
  v,f=vf; p=ps[v]
  return (v,f)+tuple(r12(z) for z in (p,CumI[v],CumI[v]+p,p,CumI[v]+p/2,
   -math.log2(p),f*(-math.log2(p))))
 cw_top=[irow(vf) for vf in top10]; cw_bot=[irow(vf) for vf in bot10]
 # prefix coding exact
 Fraction=__import__("fractions").Fraction
 def prefix(k,order):
  Cum={}; a=Fraction(0)
  for v in order: Cum[v]=a; a+=Fraction(freq[v],N)
  low=Fraction(0); width=Fraction(1)
  for tok in x[:k]:
   low=low+width*Cum[tok]; width=width*Fraction(freq[tok],N)
  high=low+width; mid=(low+high)/2
  ideal=-math.log2(float(width)) if width else 0.0
  nbits=min(64,math.ceil(ideal)+2)
  bits=""; m=mid
  for _ in range(nbits):
   m*=2
   if m>=1: bits+="1"; m-=1
   else: bits+="0"
  return low,high,mid,width,ideal,bits
 ks=sorted(set([k for k in (1,2,4,8,16,32,64,128) if k<=N]+([N] if N<=128 else [])))
 pref=[]
 for k in ks:
  low,high,mid,width,ideal,bits=prefix(k,sorted(freq))
  pref.append((k,)+tuple(r12(v) for v in (float(low),float(high),float(mid),
   math.log2(float(width)),math.log10(float(width)),ideal,ideal/k,
   ideal/k+2/k))+(bits,))
 k64=min(64,N)
 low0,high0,mid0,w0,ideal0,_=prefix(k64,sorted(freq))
 first_pos={}
 for i,tok in enumerate(x):
  if tok not in first_pos: first_pos[tok]=i
 orders=[[v for v,_ in sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))],
  sorted(freq,key=lambda v:(first_pos[v],v))]
 ord_rows=[]
 for order in orders:
  low,high,mid,width,ideal,bits=prefix(k64,order)
  ord_rows.append(tuple(r12(v) for v in (float(low),float(high),float(mid),
   math.log2(float(width)),ideal,float(low-low0),float(high-high0),
   ideal-ideal0)))
 quant=[]
 for g in (16,32):
  grid=Fraction(1,2**g)
  qlow=(low0//grid)*grid
  qhigh=-((-high0)//grid)*grid
  qw=qhigh-qlow
  quant.append(tuple(r12(v) for v in (float(qlow),float(qhigh),
   math.log2(float(qw)) if qw else 0.0,
   (-math.log2(float(qw))-ideal0) if qw else 0.0)))
 merges=(); dist=pref; max_ids=ord_rows; min_ids=quant
 def xent(q):
  X=-sum(ps[v]*math.log2(q[v]) for v in freq if q[v]>0)
  return tuple(r12(v) for v in (X,N*X,N*X+2,X-Hbits,X-Hbits,
   X/Hbits if Hbits else 0.0,N*X-Lideal,sum(q.values())))
 _sg=sgt(fs); qsg={v:_sg[4][i] for i,v in enumerate(freq)}
 qkn={v:max(freq[v]-0.75,0)/N+(0.75*V/N)/V for v in freq}
 _Hkn,_Hm,_lam,_info,_ql,_qm=kn(fs)
 qmkn={v:_qm[i] for i,v in enumerate(freq)}
 _sb=sb(fs); qsb={v:_sb[2][i] for i,v in enumerate(freq)}
 _kz=katz(fs); qkz={v:_kz[3][i] for i,v in enumerate(freq)}
 hap_m={v:((V1/N)/V1 if freq[v]==1 and V1 else ps[v]) for v in freq}
 hap_r_raw={v:(ps[v]/(1-V1/N) if freq[v]>=2 and V1<N else
  1/(V*(N+1))) for v in freq}
 _tot=sum(hap_r_raw.values()); hap_r={v:q/_tot for v,q in hap_r_raw.items()}
 def prop(w):
  t=sum(w.values()); return {v:z/t for v,z in w.items()}
 fulls=[xent({v:(freq[v]+1)/(N+V) for v in freq}),
  xent({v:(freq[v]+0.5)/(N+0.5*V) for v in freq}),
  xent({v:(freq[v]+1/V)/(N+1) for v in freq}),
  xent({v:(freq[v]+1/math.sqrt(N))/(N+V/math.sqrt(N)) for v in freq}),
  xent({v:0.9*ps[v]+0.1/V for v in freq}),
  xent(qkn),xent(qmkn),
  xent({v:freq[v]/(N+V1) for v in freq})+(r12(V1/(N+V1)),),
  xent(qsg)+(r12(V1/N),),
  xent(qsb),xent(qkz),
  xent({v:1/V for v in freq}),
  xent(hap_m),xent(hap_r),
  xent(prop({v:min(freq[v],2) for v in freq})),
  xent(prop({v:min(freq[v],5) for v in freq})),
  xent(prop({v:min(freq[v],10) for v in freq})),
  xent(prop({v:max(freq[v],2) for v in freq}))]
 # N variants Laplace/Jeffreys denominators
 dd=[]
 for Nv in (N/2,2*N):
  dd.append(xent({v:(freq[v]+1)/(Nv+V) for v in freq}))
  dd.append(xent({v:(freq[v]+0.5)/(Nv+0.5*V) for v in freq}))
 grids=[tuple(r12(v) for v in (V1,Hbits/math.log2(V1) if V1>1 else 0.0,ev)),
  tuple(r12(v) for v in (V-V1,Hbits/math.log2(V-V1) if V-V1>1 else 0.0,ev))]
 # adaptive rows
 alphas=[0.1,0.5,1.0,2.0,1/V]
 adapt=[]; prev=None
 top1=top10[0][0]
 for al in alphas:
  A=adaptive(x,al,V)
  final={v:(freq[v]+al)/(N+al*V) for v in freq}
  Hfin=-sum(q*math.log2(q) for q in final.values())
  row=[al,A,A/N if N else 0.0,A-Lideal,(A-Lideal)/N if N else 0.0,
   A/Lideal if Lideal else 0.0,Hfin,final[top1]]
  if prev is not None:
   row+= [A-prev,A/prev if prev else 0.0]
  else: row+=[0.0,0.0]
  adapt.append(tuple(r12(v) for v in row)); prev=A
 pref_adapt=[]
 for k in ks:
  Ak=adaptive(x[:k],0.5,V)
  ideal_k=sum(-math.log2(ps[t]) for t in x[:k])
  pref_adapt.append(tuple(r12(v) for v in (k,Ak,Ak/k,ideal_k,Ak-ideal_k)))
 neigh=(adapt,pref_adapt)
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
 ent_comps=[Lhuff*math.log(2),sum(ps[v]*sh[v] for v in freq)*math.log(2),fixed*math.log(2),Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
  post_ent(fs,1/math.sqrt(N)) if N else 0.0,nsb(fs),H+B1,H+B1+B2,Hg,Hhs,Hcs,sdb,jack,S2,1-S2,
  -math.log(S2) if S2>0 else 0.0,max(fs)/N if N else 0.0]
 rich_comps=[Sc,Sbc,Sz,Scb,Scl,Set,Set,Sj1,Sj2,Sboot,V/C if C>0 else float(V),
  (V-1)/math.log(N) if N>1 else 0.0,V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 ent_pairs=[tuple(r12(v) for v in (c/math.log(2)-Hbits,
  (c/math.log(2))/Hbits if Hbits else 0.0,
  c/math.log(2)-A05/N if N else 0.0,
  (c/math.log(2))/(A05/N) if N and A05 else 0.0,
  (c-H)/sdb if sdb else 0.0)) for c in ent_comps]
 rich_pairs=[tuple(r12(v) for v in (c-eff,c/eff if eff else 0.0,
  c-2**(Lterm/N),c/(2**(Lterm/N)))) for c in rich_comps]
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
  ib=sum(freq[v]*(-math.log2(ps[v])) for v in ids_k)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(ib/Lideal) if Lideal else 0.0,
   r12(sum(-math.log2(ps[v]) for v in ids_k)/len(ids_k)) if ids_k else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 ib_g=sum(freq[v]*(-math.log2(ps[v])) for v in ids_g)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(ib_g/Lideal) if Lideal else 0.0,
  r12(sum(-math.log2(ps[v]) for v in ids_g)/len(ids_g)) if ids_g else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def seq_stats(seq2):
   f2=collections.Counter(seq2); N2=len(seq2); V2=len(f2)
   Hb2=-sum((f/N2)*math.log2(f/N2) for f in f2.values()) if N2 else 0.0
   Li2=N2*Hb2; A2=adaptive(seq2,0.5,V2) if V2 else 0.0
   return Hb2,Li2,(Li2+2)/N2 if N2 else 0.0,A2,A2-Li2
  _i=x.index(v)
  Hbo,Ho,Lto,Ao,Ro=seq_stats(x[:_i]+x[_i+1:])
  Hbt,Ht,Ltt,At,Rt=seq_stats([t for t in x if t!=v])
  detail.append((v,f,r12(p),r12(CumI[v]),r12(CumI[v]+p),r12(-math.log2(p)),r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-Lideal),r12(Ho/Lideal) if Lideal else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Lto),r12(Ao),r12(Ao-A05),r12(Ro),r12(Ro-(A05-Lideal)),
   r12(Ht),r12(Ht-Lideal),r12(Ht/Lideal) if Lideal else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Ltt),r12(At),r12(At-A05),r12(Rt),r12(Rt-(A05-Lideal))))
  E.append((v,f,Ht-base,Ho-base))
 agg=(len(E),summ([e[2] for e in E]),summ([e[3] for e in E]))
 db=[sorted(e[0] for e in E if e[2]<-1),
  sorted(e[0] for e in E if -1<=e[2]<-0.1),
  sorted(e[0] for e in E if -0.1<=e[2]<0),
  sorted(e[0] for e in E if 0<=e[2]<0.1),
  sorted(e[0] for e in E if 0.1<=e[2]<1),
  sorted(e[0] for e in E if e[2]>=1)]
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
  fam,comp_rows,max_ids,min_ids,dist,cw_top,cw_bot,fulls,dd,grids,neigh,sens,x[:10],x[-10:],comp,ent_pairs,rich_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 4842.970170199397, 6.745083802506, -4842.970170199397, -1457.879289335915, -6.745083802506, -2.030472547822, 4844.970170199397, 6.747869317826, 0.00278551532, 0.999587200761, 1.000412969713, 4844, 6.74651810585, 0.001434303343, 0.99978740095, 1.000212644258, 6.782729805014, 0.037646002508, 7.236768802228, 8), [(-27.029829800603, 0.99444972694, 27.029829800603), (-353.029829800603, 0.932057384565, 353.029829800603), (-901.029829800603, 0.843135475313, 901.029829800603), (-901.029829800603, 0.843135475313, 901.029829800603), (-25.029829800603, 0.994860404558, 25.029829800603), (-351.029829800603, 0.932442296035, 351.029829800603), (-899.029829800603, 0.843483664728, 899.029829800603), (-899.029829800603, 0.843483664728, 899.029829800603), (-26.0, 0.994661190965, 26.0), (-352, 0.932255581216, 352), (-900, 0.843314763231, 900), (-900, 0.843314763231, 900)], [(0.247870069702, 0.247870069702, 0.247870069702, -441.101718511239, 441.101718511239, 0.147605978213, 0.147605978213, 0.0), (0.000341697897, 0.000341697897, 0.000341697897, -441.101718511239, 441.101718511239, -0.099922393592, -0.099922393592, 0.0)], [(0.100250244141, 0.10026550293, -16.0, -425.101718511239), (0.100264091277, 0.10026409151, -32.0, -409.101718511239)], [(1, 0.097493036212, 0.115598885794, 0.106545961003, -5.787400315682, -1.742181091935, 5.787400315682, 5.787400315682, 7.787400315682, '00011011'), (2, 0.100241695828, 0.100594734678, 0.100418215253, -11.467885427447, -3.4521775005, 11.467885427447, 5.733942713724, 6.733942713724, '00011001101101'), (4, 0.100264087927, 0.10026411395, 0.100264100938, -25.19563798165, -7.584642792367, 25.19563798165, 6.298909495412, 6.798909495412, '0001100110101010111010000111'), (8, 0.100264091489, 0.100264091489, 0.100264091489, -59.146998116942, -17.805020586681, 59.146998116942, 7.393374764618, 7.643374764618, '00011001101010101110100001010001111010001000000101011000110001'), (16, 0.100264091489, 0.100264091489, 0.100264091489, -107.221041686082, -32.276749713849, 107.221041686082, 6.70131510538, 6.82631510538, '0001100110101010111010000101000111101000100000010101100011000101'), (32, 0.100264091489, 0.100264091489, 0.100264091489, -215.006001424304, -64.723255676488, 215.006001424304, 6.718937544509, 6.781437544509, '0001100110101010111010000101000111101000100000010101100011000101'), (64, 0.100264091489, 0.100264091489, 0.100264091489, -441.101718511239, -132.784848410813, 441.101718511239, 6.892214351738, 6.923464351738, '0001100110101010111010000101000111101000100000010101100011000101'), (128, 0.100264091489, 0.100264091489, 0.100264091489, -865.61964438949, -260.577477797225, 865.61964438949, 6.762653471793, 6.778278471793, '0001100110101010111010000101000111101000100000010101100011000101')], [('checks', 43, 0.059888579387, 0.33008356546, 0.389972144847, 0.059888579387, 0.360027855153, 4.061575279121, 174.647737002201), ('Check', 33, 0.045961002786, 0.008356545961, 0.054317548747, 0.045961002786, 0.031337047354, 4.443445914465, 146.633715177332), ('root', 23, 0.032033426184, 0.800835654596, 0.83286908078, 0.032033426184, 0.816852367688, 4.964278077766, 114.178395788619), ('append', 22, 0.030640668524, 0.200557103064, 0.231197771588, 0.030640668524, 0.215877437326, 5.028408415186, 110.624985134087), ('str', 21, 0.029247910864, 0.881615598886, 0.910863509749, 0.029247910864, 0.896239554318, 5.095522611044, 107.00597483193), ('FAIL', 19, 0.026462395543, 0.059888579387, 0.08635097493, 0.026462395543, 0.073119777159, 5.239912520379, 99.55833788721), ('WARN', 14, 0.019498607242, 0.151810584958, 0.171309192201, 0.019498607242, 0.161559888579, 5.680485111765, 79.526791564716), ('PASS', 13, 0.018105849582, 0.097493036212, 0.115598885794, 0.018105849582, 0.106545961003, 5.787400315682, 75.236204103865), ('group', 13, 0.018105849582, 0.505571030641, 0.523676880223, 0.018105849582, 0.514623955432, 5.787400315682, 75.236204103865), ('Path', 12, 0.016713091922, 0.116991643454, 0.133704735376, 0.016713091922, 0.125348189415, 5.902877533102, 70.834530397223)], [('ImportError', 1, 0.00139275766, 0.08635097493, 0.087743732591, 0.00139275766, 0.08704735376, 9.487840033823, 9.487840033823), ('Iterable', 1, 0.00139275766, 0.087743732591, 0.089136490251, 0.00139275766, 0.088440111421, 9.487840033823, 9.487840033823), ('ModuleNotFoundError', 1, 0.00139275766, 0.089136490251, 0.090529247911, 0.00139275766, 0.089832869081, 9.487840033823, 9.487840033823), ('ParseError', 1, 0.00139275766, 0.115598885794, 0.116991643454, 0.00139275766, 0.116295264624, 9.487840033823, 9.487840033823), ('SystemExit', 1, 0.00139275766, 0.142061281337, 0.143454038997, 0.00139275766, 0.142757660167, 9.487840033823, 9.487840033823), ('X_OK', 1, 0.00139275766, 0.171309192201, 0.172701949861, 0.00139275766, 0.172005571031, 9.487840033823, 9.487840033823), ('__class__', 1, 0.00139275766, 0.172701949861, 0.174094707521, 0.00139275766, 0.173398328691, 9.487840033823, 9.487840033823), ('__file__', 1, 0.00139275766, 0.174094707521, 0.175487465181, 0.00139275766, 0.174791086351, 9.487840033823, 9.487840033823), ('access', 1, 0.00139275766, 0.178272980501, 0.179665738162, 0.00139275766, 0.178969359331, 9.487840033823, 9.487840033823), ('allow_unbuilt_plugin', 1, 0.00139275766, 0.197771587744, 0.199164345404, 0.00139275766, 0.198467966574, 9.487840033823, 9.487840033823)], [(6.768147934495, 4859.53021696729, 4861.53021696729, 0.023064131989, 0.023064131989, 1.003419398878, 16.560046767893, 1.0), (6.752588607265, 4848.358620016024, 4850.358620016024, 0.007504804759, 0.007504804759, 1.001112633286, 5.388449816627, 1.0), (6.745085194259, 4842.971169478029, 4844.971169478029, 1.391753e-06, 1.391753e-06, 1.000000206336, 0.000999278632, 1.0), (6.745140450931, 4843.010843768584, 4845.010843768584, 5.6648425e-05, 5.6648425e-05, 1.000008398476, 0.040673569187, 1.0), (6.751614979727, 4847.659555444026, 4849.659555444026, 0.006531177221, 0.006531177221, 1.000968287039, 4.689385244629, 1.0), (6.745083802506, 4842.970170199397, 4844.970170199397, 0.0, 0.0, 1.0, 0.0, 1.0), (6.788526905496, 4874.162318146054, 4876.162318146054, 0.04344310299, 0.04344310299, 1.006440706189, 31.192147946656, 1.0), (6.825199844099, 4900.493488062751, 4902.493488062751, 0.080116041592, 0.080116041592, 1.011877694027, 57.523317863353, 0.945981554677, 0.054018445323), (6.835932926789, 4908.199841434575, 4910.199841434575, 0.090849124283, 0.090849124283, 1.013468939296, 65.229671235178, 0.942896935933, 0.057103064067), (6.847369955314, 4916.4116279158, 4918.4116279158, 0.102286152808, 0.102286152808, 1.015164548848, 73.441457716403, 1.0), (6.831772236299, 4905.212465662578, 4907.212465662578, 0.086688433793, 0.086688433793, 1.012852091439, 62.242295463181, 1.0), (7.434628227637, 5338.063067443169, 5340.063067443169, 0.689544425131, 0.689544425131, 1.102229185777, 495.092897243771, 1.0), (6.745083802506, 4842.970170199397, 4844.970170199397, 0.0, 0.0, 1.0, 0.0, 1.0), (7.090229899967, 5090.785068176339, 5092.785068176339, 0.345146097461, 0.345146097461, 1.051170023615, 247.814897976942, 1.0), (7.309768496517, 5248.413780499279, 5250.413780499279, 0.564684694011, 0.564684694011, 1.083717965639, 405.443610299882, 1.0), (7.025167483348, 5044.070253043524, 5046.070253043524, 0.280083680841, 0.280083680841, 1.041524121722, 201.100082844127, 1.0), (6.859174131487, 4924.887026407342, 4926.887026407342, 0.11409032898, 0.11409032898, 1.016914590288, 81.916856207945, 1.0), (6.768096780032, 4859.493488062752, 4861.493488062752, 0.023012977526, 0.023012977526, 1.003411814916, 16.523317863354, 1.0)], 0.6107434329284556, [(41, 1.258986155747, 0.90725233273), (132, 0.957510850219, 0.90725233273)], ([(0.1, 5388.097502443518, 7.504314070256, 545.127332244121, 0.759230267749, 1.112560538902, 6.774976042518, 0.058615531076, 0.0, 0.0), (0.5, 5155.857819179088, 7.180860472394, 312.88764897969, 0.435776669888, 1.06460656126, 6.875603805463, 0.054070851461, -232.239683264431, 0.956897646496), (1.0, 5109.37500448706, 7.116121176166, 266.404834287663, 0.37103737366, 1.055008563944, 6.970194203383, 0.049382716049, -46.482814692027, 0.990984465375), (2.0, 5100.854330550103, 7.10425394227, 257.884160350706, 0.359170139764, 1.05324917381, 7.096866522825, 0.042293233083, -8.520673936957, 0.998332345164), (0.005780346821, 6020.024395827246, 8.384435091681, 1177.054225627849, 1.639351289175, 1.243043872719, 6.746872723828, 0.059813324544, 919.170065277142, 1.180199238346)], [(1, 7.434628227637, 7.434628227637, 5.787400315682, 1.647227911955), (2, 14.885839339469, 7.442919669735, 11.467885427447, 3.417953912022), (4, 29.837260666816, 7.459315166704, 25.19563798165, 4.641622685166), (8, 59.931082312588, 7.491385289073, 59.146998116942, 0.784084195645), (16, 116.938714368618, 7.308669648039, 107.221041686082, 9.717672682535), (32, 225.26921150702, 7.039662859594, 215.006001424304, 10.263210082716), (64, 422.632102052768, 6.603626594575, 441.101718511239, -18.469616458471), (128, 866.085528812158, 6.766293193845, 865.61964438949, 0.465884422668)]), [(6.78859527121, 0.043511468704, 1.006450841825, 6.750906410946, 0.00582260844, 0.037688860264, 9), (6.776847977685, 0.031764175179, 1.004709233585, 6.739247754887, -0.005836047619, 0.037600222798, 9)], ['PASS', 'WARN', 'FAIL', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'TOOLS', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'dataclass', 'Check'], ['print', 'render_text', 'root', 'checks', 'strict', 'args', 'failed', '__name__', 'SystemExit', 'main'], (4.701430040845, 5.016145891629, 5.54517744448, 4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(0.037646002508, 1.005581250524, -0.39813066738, 0.944556690816, 0.647800638229), (0.491684999722, 1.072895313701, 0.055908329834, 1.007785742398, 8.460761711998), (1.254916197494, 1.186049014992, 0.819139527606, 1.114072614383, 21.594205480175), (-0.424755749412, 0.937027357725, -0.8605324193, 0.880163049734, -7.30906410325), (0.117028987895, 1.017350264477, -0.318747681993, 0.955611492074, 2.013798225568), (-0.149010983907, 0.977908208664, -0.584787653795, 0.91856301121, -2.564134411302), (0.152263316386, 1.022573969552, -0.283513353502, 0.960518192131, 2.620099531505), (0.121880812774, 1.018069577242, -0.313895857115, 0.956287152728, 2.097286910775), (0.0, 1.0, -0.435776669888, 0.939314143261, 0.0), (0.118854667432, 1.017620932654, -0.316922002457, 0.955865734521, 2.045213948088), (-0.288570643003, 0.957217634139, -0.724347312891, 0.899128061926, -4.965633380939), (0.228275469108, 1.03384323691, -0.207501200781, 0.971103574345, 3.928092884478), (-0.15750412887, 0.976649047887, -0.593280798758, 0.917380263683, -2.71028179379), (0.092653593457, 1.013736462907, -0.343123076431, 0.952216997148, 1.594354060915), (-0.014538473218, 0.99784458227, -0.450315143107, 0.937289528903, -0.250173500568), (-0.146929002471, 0.978216875168, -0.582705672359, 0.918852946022, -2.528308325846), (0.212411400053, 1.031491291476, -0.223365269835, 0.968894358734, 3.655108945308), (0.172801912976, 1.025618942334, -0.262974756913, 0.963378378131, 2.973521278643), (0.158849406816, 1.023550397811, -0.276927263072, 0.961435365004, 2.733430915973), (0.19707867481, 1.029218121017, -0.238697995078, 0.966759137572, 3.391268204292), (0.170808028319, 1.025323336718, -0.264968641569, 0.963100711595, 2.939211135014), (0.290845648221, 1.043119649323, -0.144931021667, 0.979817039723, 5.004780959279), (-6.686970240576, 0.008615691611, -7.122746910465, 0.008092840984, -115.067292703047), (0.232103237456, 1.03441072702, -0.203673432432, 0.971636625831, 3.99395992518), (-6.722930859202, 0.003284309573, -7.158707529091, 0.003084998433, -115.686091782503), (-5.324541704921, 0.210604069449, -5.760318374809, 0.197823381062, -91.623048529806), (-0.719959631908, 0.893261573468, -1.155736301796, 0.83905322959, -12.388840194979), (-6.658682846018, 0.012809471167, -7.094459515906, 0.012032117435, -114.580532063726)], [(82.884477207213, 1.772681749895, 82.67716594799, 1.769262407494), (82.131415982723, 1.765661416482, 81.9241047235, 1.762255615668), (83.17769237595, 1.775415217214, 82.970381116727, 1.771990602202), (200.55717355848, 2.869672983902, 200.349862299257, 2.864137644854), (144.275553475717, 2.344993548647, 144.068242216494, 2.340470268667), (66.731415982723, 1.622096549461, 66.5241047235, 1.618967672261), (66.731415982723, 1.622096549461, 66.5241047235, 1.618967672261), (106.674312918656, 1.994459970698, 106.467001659433, 1.990612838214), (98.764746985081, 1.920723880994, 98.557435725858, 1.917018978742), (89.051457875514, 1.830172773243, 88.844146616291, 1.82664253587), (76.208520857169, 1.710445854724, 76.001209597946, 1.707146559723), (-81.114733810244, 0.243816495264, -81.322045069467, 0.243346195347), (-100.81228135932, 0.060188196918, -101.019592618543, 0.060072099342), (-107.027636942068, 0.002246203559, -107.234948201291, 0.002241870836)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 0.080322906753, 9.487840033823), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 0.171755822167, 8.487840033823), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 0.122386839925, 7.902877533102), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 0.111321041321, 7.487840033823), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 0.059186091899, 7.165911938936), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 0.042760190279, 6.902877533102), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 0.057935598369, 6.680485111765), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 0.032151377221, 6.487840033823), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 0.011740984002, 6.317915032381), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 0.063658372055, 6.165911938936), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 0.246780776008, 5.316421763366)], [('Check', 33, 0.045961002786, 0.008356545961, 0.054317548747, 4.443445914465, 0.14155814241, 0.030277641617, 4838.505646192541, -4.464524006856, 0.999078143402, 6.748264499571, 0.003180697065, 6.75105389985, 5151.230032778446, -4.627786400642, 312.724386585905, -0.163262393786, 4649.838753679079, -193.131416520318, 0.960121287199, 6.788085771794, 0.043001969288, 6.791005479823, 4956.134032031027, -199.72378714806, 306.295278351949, -6.592370627742), ('FAIL', 19, 0.026462395543, 0.059888579387, 0.08635097493, 5.239912520379, 0.096112230094, 0.020557289099, 4837.692612983178, -5.277557216219, 0.998910264356, 6.747130562041, 0.002046759535, 6.74991996232, 5150.417118331046, -5.440700848041, 312.724505347868, -0.163143631822, 4716.366551787305, -126.603618412092, 0.973858270036, 6.747305510425, 0.002221707919, 6.750166740754, 5025.013550244696, -130.844268934392, 308.646998457391, -4.2406505223), ('Optional', 3, 0.004178272981, 0.093314763231, 0.097493036212, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641011, -29.649748538077, 311.265563583388, -1.622085396302), ('PASS', 13, 0.018105849582, 0.097493036212, 0.115598885794, 5.787400315682, 0.072631981547, 0.015535136798, 4837.126806580893, -5.843363618505, 0.998793433903, 6.746341431773, 0.001257629266, 6.749130832051, 5149.851521155193, -6.006298023894, 312.7247145743, -0.16293440539, 4749.14975258702, -93.820417612377, 0.980627504545, 6.736382627783, -0.008701174723, 6.739219507216, 5058.790151259174, -97.067667919913, 309.640398672154, -3.247250307536), ('Path', 12, 0.016713091922, 0.116991643454, 0.133704735376, 5.902877533102, 0.068382667174, 0.014626257835, 4837.006442457356, -5.963727742042, 0.998768580534, 6.746173559913, 0.001089757407, 6.748962960192, 5149.731226921475, -6.126592257612, 312.72478446412, -0.162864515571, 4754.968783452553, -88.001386746844, 0.981829046297, 6.735083262681, -0.010000539825, 6.73791612387, 5064.773828953873, -91.083990225215, 309.80504550132, -3.08260347837), ('WARN', 14, 0.019498607242, 0.151810584958, 0.171309192201, 5.680485111765, 0.076774054808, 0.016421078134, 4837.237892826683, -5.732277372714, 0.99881637153, 6.746496363775, 0.001412561269, 6.749285764054, 5149.962552467582, -5.895266711505, 312.724659640899, -0.162989338792, 4743.44385434391, -99.526315855487, 0.979449322965, 6.737846384011, -0.007237418495, 6.740687293102, 5052.919329918274, -102.938489260813, 309.475475574364, -3.412173405326), ('action', 4, 0.005571030641, 0.179665738162, 0.185236768802, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887476, -7.842799291611, 312.729267135927, -0.158381843763, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373291, -37.486249805796, 311.107434942068, -1.780214037622), ('add_argument', 5, 0.006963788301, 0.185236768802, 0.192200557103, 7.165911938936, 0.03458935694, 0.007398261487, 4835.650280728149, -7.319889471249, 0.998488553674, 6.74428212096, -0.000801681546, 6.747071521239, 5148.377589966861, -7.480229212227, 312.727309238712, -0.160339740978, 4799.952310363376, -43.017859836022, 0.99111746339, 6.732050926176, -0.01303287633, 6.734855975264, 5110.899442681802, -44.958376497286, 310.947132318426, -1.940516661264), ('allow_unbuilt', 4, 0.005571030641, 0.192200557103, 0.197771587744, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887475, -7.842799291612, 312.729267135926, -0.158381843764, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373297, -37.486249805791, 311.107434942073, -1.780214037617), ('append', 22, 0.030640668524, 0.200557103064, 0.231197771588, 5.028408415186, 0.106795816915, 0.022842384166, 4837.909469985379, -5.060700214019, 0.998955042043, 6.747433012532, 0.002349210026, 6.750222412811, 5150.633929720119, -5.223889458968, 312.724459734741, -0.16318924495, 4701.097194635182, -141.872975564215, 0.970705379018, 6.754449992292, 0.009366189786, 6.75732355551, 5009.244166084171, -146.613653094916, 308.146971448989, -4.740677530701), ('arg', 3, 0.004178272981, 0.231197771588, 0.235376044568, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060306, -8.328226118781, 312.73406530443, -0.15358367526, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641014, -29.649748538073, 311.265563583392, -1.622085396299), ('args', 7, 0.009749303621, 0.238161559889, 0.24791086351, 6.680485111765, 0.045144729721, 0.009655933062, 4836.182349703788, -6.78782049561, 0.99859841786, 6.745024197634, -5.9604872e-05, 6.747813597913, 5148.908104683556, -6.949714495531, 312.725754979769, -0.161893999922, 4786.157298348254, -56.812871851143, 0.988269002316, 6.731585511038, -0.013498291468, 6.73439845056, 5096.780633168369, -59.077186010719, 310.623334820115, -2.264314159575), ('argv', 3, 0.004178272981, 0.24791086351, 0.25208913649, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060303, -8.328226118784, 312.734065304428, -0.153583675263, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641009, -29.649748538079, 311.265563583386, -1.622085396304), ('attrib', 3, 0.004178272981, 0.25348189415, 0.257660167131, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060304, -8.328226118783, 312.734065304428, -0.153583675262, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641015, -29.649748538072, 311.265563583393, -1.622085396298), ('b', 7, 0.009749303621, 0.257660167131, 0.267409470752, 6.680485111765, 0.045144729721, 0.009655933062, 4836.182349703788, -6.78782049561, 0.99859841786, 6.745024197634, -5.9604872e-05, 6.747813597913, 5148.908104683559, -6.949714495528, 312.725754979771, -0.161893999919, 4786.157298348254, -56.812871851143, 0.988269002316, 6.731585511038, -0.013498291468, 6.73439845056, 5096.780633168369, -59.077186010719, 310.623334820115, -2.264314159575), ('base', 3, 0.004178272981, 0.267409470752, 0.271587743733, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060306, -8.328226118781, 312.73406530443, -0.15358367526, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641013, -29.649748538074, 311.265563583391, -1.6220853963), ('bool', 4, 0.005571030641, 0.271587743733, 0.277158774373, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887475, -7.842799291612, 312.729267135926, -0.158381843764, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373298, -37.486249805789, 311.107434942075, -1.780214037615), ('c', 6, 0.008356545961, 0.279944289694, 0.288300835655, 6.902877533102, 0.039983649859, 0.008552038056, 4835.940774783602, -7.029395415795, 0.998548536297, 6.744687273059, -0.000396529447, 6.747476673338, 5148.667096584054, -7.190722595034, 312.726321800452, -0.161327179238, 4792.933003766849, -50.037166432548, 0.989668082876, 6.731647477201, -0.013436325305, 6.734456465965, 5103.718629364223, -52.139189814864, 310.785625597375, -2.102023382316), ('cand', 4, 0.005571030641, 0.288300835655, 0.293871866295, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887476, -7.842799291611, 312.729267135927, -0.158381843763, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373303, -37.486249805785, 311.10743494208, -1.780214037611), ('candidates', 4, 0.005571030641, 0.293871866295, 0.299442896936, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887476, -7.842799291611, 312.729267135927, -0.158381843763, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373303, -37.486249805785, 311.10743494208, -1.780214037611), ('check', 10, 0.013927576602, 0.302228412256, 0.316155988858, 6.165911938936, 0.059524853427, 0.012731674411, 4836.730596189605, -6.239574009793, 0.998711622457, 6.745788837085, 0.000705034578, 6.748578237363, 5149.455592478861, -6.402226700226, 312.724996289257, -0.162652690434, 4766.985036322082, -75.985133877315, 0.984310220545, 6.733029712319, -0.012054090187, 6.735854571076, 5077.118483250814, -78.739335928273, 310.133446928732, -2.754202050958), ('checks', 43, 0.059888579387, 0.33008356546, 0.389972144847, 4.061575279121, 0.168602488154, 0.03606211289, 4838.892692949194, -4.077477250203, 0.999158062696, 6.748804313737, 0.003720511231, 6.751593714016, 5151.617055901553, -4.240763277535, 312.724362952358, -0.163286027332, 4608.182402424916, -234.787767774481, 0.951519881494, 6.826936892481, 0.081853089975, 6.829899855444, 4912.769399589241, -243.088419589846, 304.586997164325, -8.300651815365), ('colour', 7, 0.009749303621, 0.392757660167, 0.402506963788, 6.680485111765, 0.045144729721, 0.009655933062, 4836.182349703788, -6.78782049561, 0.99859841786, 6.745024197634, -5.9604872e-05, 6.747813597913, 5148.90810468356, -6.949714495528, 312.725754979772, -0.161893999918, 4786.157298348254, -56.812871851143, 0.988269002316, 6.731585511038, -0.013498291468, 6.73439845056, 5096.780633168371, -59.077186010717, 310.623334820117, -2.264314159574), ('counts', 10, 0.013927576602, 0.402506963788, 0.41643454039, 6.165911938936, 0.059524853427, 0.012731674411, 4836.730596189605, -6.239574009793, 0.998711622457, 6.745788837085, 0.000705034578, 6.748578237363, 5149.45559247886, -6.402226700227, 312.724996289256, -0.162652690435, 4766.985036322082, -75.985133877315, 0.984310220545, 6.733029712319, -0.012054090187, 6.735854571076, 5077.118483250814, -78.739335928273, 310.133446928732, -2.754202050958), ('detail', 10, 0.013927576602, 0.422005571031, 0.435933147632, 6.165911938936, 0.059524853427, 0.012731674411, 4836.730596189605, -6.239574009793, 0.998711622457, 6.745788837085, 0.000705034578, 6.748578237363, 5149.455592478862, -6.402226700226, 312.724996289257, -0.162652690433, 4766.985036322082, -75.985133877315, 0.984310220545, 6.733029712319, -0.012054090187, 6.735854571076, 5077.118483250816, -78.739335928271, 310.133446928734, -2.754202050956), ('diffuse', 4, 0.005571030641, 0.438718662953, 0.444289693593, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887475, -7.842799291612, 312.729267135926, -0.158381843764, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373302, -37.486249805786, 311.107434942079, -1.780214037612), ('exc', 4, 0.005571030641, 0.452646239554, 0.458217270195, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887473, -7.842799291614, 312.729267135925, -0.158381843766, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.3715693733, -37.486249805787, 311.107434942077, -1.780214037613), ('expected', 5, 0.006963788301, 0.461002785515, 0.467966573816, 7.165911938936, 0.03458935694, 0.007398261487, 4835.650280728149, -7.319889471249, 0.998488553674, 6.74428212096, -0.000801681546, 6.747071521239, 5148.377589966862, -7.480229212226, 312.727309238713, -0.160339740977, 4799.952310363376, -43.017859836022, 0.99111746339, 6.732050926176, -0.01303287633, 6.734855975264, 5110.8994426818, -44.958376497288, 310.947132318424, -1.940516661266), ('failed', 5, 0.006963788301, 0.467966573816, 0.474930362117, 7.165911938936, 0.03458935694, 0.007398261487, 4835.650280728149, -7.319889471249, 0.998488553674, 6.74428212096, -0.000801681546, 6.747071521239, 5148.377589966861, -7.480229212227, 312.727309238712, -0.160339740978, 4799.952310363376, -43.017859836022, 0.99111746339, 6.732050926176, -0.01303287633, 6.734855975264, 5110.899442681804, -44.958376497283, 310.947132318429, -1.940516661261), ('found', 3, 0.004178272981, 0.486072423398, 0.490250696379, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641015, -29.649748538072, 311.265563583393, -1.622085396298), ('g', 6, 0.008356545961, 0.490250696379, 0.49860724234, 6.902877533102, 0.039983649859, 0.008552038056, 4835.940774783602, -7.029395415795, 0.998548536297, 6.744687273059, -0.000396529447, 6.747476673338, 5148.667096584056, -7.190722595032, 312.726321800454, -0.161327179237, 4792.933003766849, -50.037166432548, 0.989668082876, 6.731647477201, -0.013436325305, 6.734456465965, 5103.718629364224, -52.139189814863, 310.785625597376, -2.102023382315), ('get', 4, 0.005571030641, 0.49860724234, 0.504178272981, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887476, -7.842799291611, 312.729267135927, -0.158381843763, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373301, -37.486249805786, 311.107434942078, -1.780214037612), ('group', 13, 0.018105849582, 0.505571030641, 0.523676880223, 5.787400315682, 0.072631981547, 0.015535136798, 4837.126806580893, -5.843363618505, 0.998793433903, 6.746341431773, 0.001257629266, 6.749130832051, 5149.851521155192, -6.006298023895, 312.724714574299, -0.162934405391, 4749.14975258702, -93.820417612377, 0.980627504545, 6.736382627783, -0.008701174723, 6.739219507216, 5058.790151259179, -97.067667919909, 309.640398672159, -3.247250307531), ('help', 5, 0.006963788301, 0.523676880223, 0.530640668524, 7.165911938936, 0.03458935694, 0.007398261487, 4835.650280728149, -7.319889471249, 0.998488553674, 6.74428212096, -0.000801681546, 6.747071521239, 5148.377589966861, -7.480229212227, 312.727309238712, -0.160339740978, 4799.952310363376, -43.017859836022, 0.99111746339, 6.732050926176, -0.01303287633, 6.734855975264, 5110.899442681802, -44.958376497286, 310.947132318426, -1.940516661264), ('hint', 5, 0.006963788301, 0.533426183844, 0.540389972145, 7.165911938936, 0.03458935694, 0.007398261487, 4835.650280728149, -7.319889471249, 0.998488553674, 6.74428212096, -0.000801681546, 6.747071521239, 5148.377589966861, -7.480229212227, 312.727309238712, -0.160339740978, 4799.952310363376, -43.017859836022, 0.99111746339, 6.732050926176, -0.01303287633, 6.734855975264, 5110.899442681804, -44.958376497283, 310.947132318429, -1.940516661261), ('is_file', 10, 0.013927576602, 0.545961002786, 0.559888579387, 6.165911938936, 0.059524853427, 0.012731674411, 4836.730596189605, -6.239574009793, 0.998711622457, 6.745788837085, 0.000705034578, 6.748578237363, 5149.455592478862, -6.402226700226, 312.724996289257, -0.162652690433, 4766.985036322082, -75.985133877315, 0.984310220545, 6.733029712319, -0.012054090187, 6.735854571076, 5077.118483250819, -78.739335928269, 310.133446928737, -2.754202050954), ('join', 3, 0.004178272981, 0.565459610028, 0.569637883008, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060309, -8.328226118779, 312.734065304433, -0.153583675257, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.20807064101, -29.649748538078, 311.265563583387, -1.622085396303), ('len', 4, 0.005571030641, 0.572423398329, 0.577994428969, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887475, -7.842799291612, 312.729267135926, -0.158381843764, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373299, -37.486249805788, 311.107434942076, -1.780214037614), ('line', 3, 0.004178272981, 0.577994428969, 0.58217270195, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060304, -8.328226118783, 312.734065304428, -0.153583675262, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641012, -29.649748538075, 311.26556358339, -1.6220853963), ('lines', 6, 0.008356545961, 0.58217270195, 0.590529247911, 6.902877533102, 0.039983649859, 0.008552038056, 4835.940774783602, -7.029395415795, 0.998548536297, 6.744687273059, -0.000396529447, 6.747476673338, 5148.667096584055, -7.190722595033, 312.726321800453, -0.161327179238, 4792.933003766849, -50.037166432548, 0.989668082876, 6.731647477201, -0.013436325305, 6.734456465965, 5103.718629364221, -52.139189814867, 310.785625597372, -2.102023382318), ('link', 7, 0.009749303621, 0.590529247911, 0.600278551532, 6.680485111765, 0.045144729721, 0.009655933062, 4836.182349703788, -6.78782049561, 0.99859841786, 6.745024197634, -5.9604872e-05, 6.747813597913, 5148.908104683558, -6.949714495529, 312.72575497977, -0.16189399992, 4786.157298348254, -56.812871851143, 0.988269002316, 6.731585511038, -0.013498291468, 6.73439845056, 5096.780633168371, -59.077186010717, 310.623334820117, -2.264314159574), ('list', 12, 0.016713091922, 0.600278551532, 0.616991643454, 5.902877533102, 0.068382667174, 0.014626257835, 4837.006442457356, -5.963727742042, 0.998768580534, 6.746173559913, 0.001089757407, 6.748962960192, 5149.731226921476, -6.126592257611, 312.724784464121, -0.16286451557, 4754.968783452553, -88.001386746844, 0.981829046297, 6.735083262681, -0.010000539825, 6.73791612387, 5064.773828953868, -91.083990225219, 309.805045501315, -3.082603478375), ('m', 3, 0.004178272981, 0.618384401114, 0.622562674095, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641012, -29.649748538075, 311.26556358339, -1.6220853963), ('matched', 6, 0.008356545961, 0.625348189415, 0.633704735376, 6.902877533102, 0.039983649859, 0.008552038056, 4835.940774783602, -7.029395415795, 0.998548536297, 6.744687273059, -0.000396529447, 6.747476673338, 5148.667096584057, -7.190722595031, 312.726321800455, -0.161327179236, 4792.933003766849, -50.037166432548, 0.989668082876, 6.731647477201, -0.013436325305, 6.734456465965, 5103.718629364224, -52.139189814863, 310.785625597376, -2.102023382315), ('minimum', 3, 0.004178272981, 0.640668523677, 0.644846796657, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060306, -8.328226118781, 312.73406530443, -0.15358367526, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641012, -29.649748538075, 311.26556358339, -1.6220853963), ('missing', 4, 0.005571030641, 0.644846796657, 0.650417827298, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887479, -7.842799291609, 312.72926713593, -0.15838184376, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373302, -37.486249805786, 311.107434942079, -1.780214037612), ('model', 3, 0.004178272981, 0.650417827298, 0.654596100279, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641014, -29.649748538073, 311.265563583392, -1.622085396299), ('name', 12, 0.016713091922, 0.654596100279, 0.671309192201, 5.902877533102, 0.068382667174, 0.014626257835, 4837.006442457356, -5.963727742042, 0.998768580534, 6.746173559913, 0.001089757407, 6.748962960192, 5149.731226921474, -6.126592257613, 312.724784464119, -0.162864515572, 4754.968783452553, -88.001386746844, 0.981829046297, 6.735083262681, -0.010000539825, 6.73791612387, 5064.773828953863, -91.083990225225, 309.80504550131, -3.08260347838), ('ok', 5, 0.006963788301, 0.672701949861, 0.679665738162, 7.165911938936, 0.03458935694, 0.007398261487, 4835.650280728149, -7.319889471249, 0.998488553674, 6.74428212096, -0.000801681546, 6.747071521239, 5148.37758996686, -7.480229212228, 312.727309238711, -0.160339740979, 4799.952310363376, -43.017859836022, 0.99111746339, 6.732050926176, -0.01303287633, 6.734855975264, 5110.899442681796, -44.958376497291, 310.947132318421, -1.94051666127), ('os', 3, 0.004178272981, 0.679665738162, 0.683844011142, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641014, -29.649748538073, 311.265563583392, -1.622085396299), ('p', 4, 0.005571030641, 0.683844011142, 0.689415041783, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887477, -7.84279929161, 312.729267135928, -0.158381843762, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.3715693733, -37.486249805787, 311.107434942077, -1.780214037613), ('parser', 7, 0.009749303621, 0.694986072423, 0.704735376045, 6.680485111765, 0.045144729721, 0.009655933062, 4836.182349703788, -6.78782049561, 0.99859841786, 6.745024197634, -5.9604872e-05, 6.747813597913, 5148.908104683559, -6.949714495528, 312.725754979771, -0.161893999919, 4786.157298348254, -56.812871851143, 0.988269002316, 6.731585511038, -0.013498291468, 6.73439845056, 5096.780633168366, -59.077186010722, 310.623334820112, -2.264314159578), ('path', 10, 0.013927576602, 0.704735376045, 0.718662952646, 6.165911938936, 0.059524853427, 0.012731674411, 4836.730596189605, -6.239574009793, 0.998711622457, 6.745788837085, 0.000705034578, 6.748578237363, 5149.455592478861, -6.402226700226, 312.724996289257, -0.162652690434, 4766.985036322082, -75.985133877315, 0.984310220545, 6.733029712319, -0.012054090187, 6.735854571076, 5077.118483250819, -78.739335928269, 310.133446928737, -2.754202050954), ('plugin', 4, 0.005571030641, 0.721448467967, 0.727019498607, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887475, -7.842799291612, 312.729267135926, -0.158381843764, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373302, -37.486249805786, 311.107434942079, -1.780214037612), ('print', 3, 0.004178272981, 0.727019498607, 0.731197771588, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060302, -8.328226118785, 312.734065304427, -0.153583675264, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641011, -29.649748538077, 311.265563583388, -1.622085396302), ('proc', 8, 0.011142061281, 0.731197771588, 0.742339832869, 6.487840033823, 0.050106161865, 0.01071712574, 4836.389155799308, -6.581014400089, 0.998641120187, 6.745312630125, 0.000228827618, 6.748102030403, 5149.114555561026, -6.743263618062, 312.725399761717, -0.162249217973, 4779.590428132798, -63.3797420666, 0.986913043063, 6.731817504412, -0.013266298094, 6.734634405821, 5090.050899143437, -65.80692003565, 310.46047101064, -2.427177969051), ('r', 7, 0.009749303621, 0.742339832869, 0.75208913649, 6.680485111765, 0.045144729721, 0.009655933062, 4836.182349703788, -6.78782049561, 0.99859841786, 6.745024197634, -5.9604872e-05, 6.747813597913, 5148.908104683559, -6.949714495528, 312.725754979771, -0.161893999919, 4786.157298348254, -56.812871851143, 0.988269002316, 6.731585511038, -0.013498291468, 6.73439845056, 5096.780633168369, -59.077186010719, 310.623334820115, -2.264314159575), ('readme', 3, 0.004178272981, 0.75348189415, 0.757660167131, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060308, -8.32822611878, 312.734065304432, -0.153583675258, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641015, -29.649748538072, 311.265563583393, -1.622085396298), ('rel', 9, 0.012534818942, 0.757660167131, 0.770194986072, 6.317915032381, 0.054893043072, 0.011740984002, 4836.569965266693, -6.400204932705, 0.998678454604, 6.745564805114, 0.000481002608, 6.748354205393, 5149.295127806668, -6.562691372419, 312.725162539976, -0.162486439714, 4773.206399350244, -69.763770849153, 0.985594837796, 6.732308038576, -0.01277576393, 6.735128913047, 5083.503550934519, -72.354268244569, 310.297151584275, -2.590497395416), ('returncode', 4, 0.005571030641, 0.781337047354, 0.786908077994, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887475, -7.842799291612, 312.729267135926, -0.158381843764, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373303, -37.486249805785, 311.10743494208, -1.780214037611), ('rgb', 8, 0.011142061281, 0.786908077994, 0.798050139276, 6.487840033823, 0.050106161865, 0.01071712574, 4836.389155799308, -6.581014400089, 0.998641120187, 6.745312630125, 0.000228827618, 6.748102030403, 5149.114555561027, -6.74326361806, 312.725399761719, -0.162249217971, 4779.590428132798, -63.3797420666, 0.986913043063, 6.731817504412, -0.013266298094, 6.734634405821, 5090.050899143434, -65.806920035653, 310.460471010637, -2.427177969053), ('root', 23, 0.032033426184, 0.800835654596, 0.83286908078, 4.964278077766, 0.110226229975, 0.023576109655, 4837.975069633002, -4.995100566395, 0.998968587377, 6.74752450437, 0.002440701863, 6.750313904649, 5150.699518061748, -5.15830111734, 312.724448428746, -0.163200550945, 4696.147022393312, -146.823147806085, 0.969683243413, 6.757046075386, 0.01196227288, 6.759923773228, 5004.126840442354, -151.730978736733, 307.979818049042, -4.907830930648), ('run', 4, 0.005571030641, 0.83286908078, 0.838440111421, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887475, -7.842799291612, 312.729267135926, -0.158381843764, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373291, -37.486249805796, 311.107434942068, -1.780214037622), ('s', 6, 0.008356545961, 0.838440111421, 0.846796657382, 6.902877533102, 0.039983649859, 0.008552038056, 4835.940774783602, -7.029395415795, 0.998548536297, 6.744687273059, -0.000396529447, 6.747476673338, 5148.667096584056, -7.190722595032, 312.726321800454, -0.161327179237, 4792.933003766849, -50.037166432548, 0.989668082876, 6.731647477201, -0.013436325305, 6.734456465965, 5103.718629364223, -52.139189814865, 310.785625597374, -2.102023382316), ('shutil', 3, 0.004178272981, 0.848189415042, 0.852367688022, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060304, -8.328226118783, 312.734065304428, -0.153583675262, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641013, -29.649748538074, 311.265563583391, -1.6220853963), ('spec', 4, 0.005571030641, 0.852367688022, 0.857938718663, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887474, -7.842799291613, 312.729267135926, -0.158381843765, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373304, -37.486249805784, 311.107434942081, -1.78021403761), ('st_size', 3, 0.004178272981, 0.860724233983, 0.864902506964, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641015, -29.649748538072, 311.265563583393, -1.622085396298), ('stat', 3, 0.004178272981, 0.866295264624, 0.870473537604, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641015, -29.649748538072, 311.265563583393, -1.622085396298), ('status', 5, 0.006963788301, 0.870473537604, 0.877437325905, 7.165911938936, 0.03458935694, 0.007398261487, 4835.650280728149, -7.319889471249, 0.998488553674, 6.74428212096, -0.000801681546, 6.747071521239, 5148.37758996686, -7.480229212228, 312.727309238711, -0.160339740979, 4799.952310363376, -43.017859836022, 0.99111746339, 6.732050926176, -0.01303287633, 6.734855975264, 5110.899442681809, -44.958376497279, 310.947132318433, -1.940516661257), ('str', 21, 0.029247910864, 0.881615598886, 0.910863509749, 5.095522611044, 0.103302074872, 0.022095113344, 4837.840744234319, -5.129425965079, 0.998940851216, 6.747337160717, 0.002253358211, 6.750126560996, 5150.565216970037, -5.292602209051, 312.724472735718, -0.163176243972, 4706.115039363091, -136.855130836307, 0.971741487966, 6.751958449588, 0.006874647082, 6.754827890047, 5014.428926126778, -141.42889305231, 308.313886763687, -4.573762216003), ('strict', 4, 0.005571030641, 0.910863509749, 0.91643454039, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887474, -7.842799291613, 312.729267135926, -0.158381843765, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373294, -37.486249805794, 311.107434942071, -1.78021403762), ('subprocess', 4, 0.005571030641, 0.91922005571, 0.924791086351, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887474, -7.842799291613, 312.729267135926, -0.158381843765, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373304, -37.486249805784, 311.107434942081, -1.78021403761), ('tail', 3, 0.004178272981, 0.933147632312, 0.937325905292, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641012, -29.649748538076, 311.265563583389, -1.622085396301), ('text', 5, 0.006963788301, 0.937325905292, 0.944289693593, 7.165911938936, 0.03458935694, 0.007398261487, 4835.650280728149, -7.319889471249, 0.998488553674, 6.74428212096, -0.000801681546, 6.747071521239, 5148.37758996686, -7.480229212228, 312.727309238711, -0.160339740979, 4799.952310363376, -43.017859836022, 0.99111746339, 6.732050926176, -0.01303287633, 6.734855975264, 5110.899442681799, -44.958376497289, 310.947132318423, -1.940516661267), ('tool', 4, 0.005571030641, 0.947075208914, 0.952646239554, 7.487840033823, 0.028914625114, 0.006184502296, 4835.285752751549, -7.684417447848, 0.998413284167, 6.74377371374, -0.001310088766, 6.746563114019, 5148.015019887474, -7.842799291613, 312.729267135926, -0.158381843765, 4807.264134431223, -35.706035768174, 0.992627244333, 6.732862933377, -0.012220869129, 6.735664053825, 5118.371569373304, -37.486249805784, 311.107434942081, -1.78021403761), ('tuple', 3, 0.004178272981, 0.955431754875, 0.959610027855, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641014, -29.649748538073, 311.265563583392, -1.622085396299), ('validator', 3, 0.004178272981, 0.963788300836, 0.967966573816, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641013, -29.649748538074, 311.265563583391, -1.6220853963), ('visual', 3, 0.004178272981, 0.967966573816, 0.972144846797, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060305, -8.328226118782, 312.734065304429, -0.153583675261, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641013, -29.649748538074, 311.265563583391, -1.6220853963), ('visuals', 3, 0.004178272981, 0.972144846797, 0.976323119777, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060308, -8.32822611878, 312.734065304432, -0.153583675258, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641012, -29.649748538075, 311.26556358339, -1.6220853963), ('w', 3, 0.004178272981, 0.976323119777, 0.980501392758, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060308, -8.32822611878, 312.734065304432, -0.153583675258, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641014, -29.649748538073, 311.265563583392, -1.622085396299), ('which', 3, 0.004178272981, 0.980501392758, 0.984679665738, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060304, -8.328226118783, 312.734065304428, -0.153583675262, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641013, -29.649748538074, 311.265563583391, -1.6220853963), ('world', 8, 0.011142061281, 0.984679665738, 0.995821727019, 6.487840033823, 0.050106161865, 0.01071712574, 4836.389155799308, -6.581014400089, 0.998641120187, 6.745312630125, 0.000228827618, 6.748102030403, 5149.114555561026, -6.743263618062, 312.725399761717, -0.162249217973, 4779.590428132798, -63.3797420666, 0.986913043063, 6.731817504412, -0.013266298094, 6.734634405821, 5090.050899143435, -65.806920035652, 310.460471010638, -2.427177969053), ('wrong', 3, 0.004178272981, 0.995821727019, 1.0, 7.902877533102, 0.022887983066, 0.004895473597, 4834.795527755876, -8.174642443521, 0.998312060129, 6.74308999687, -0.001993805636, 6.745879397149, 5147.529593060306, -8.328226118781, 312.73406530443, -0.15358367526, 4814.942507057623, -28.027663141775, 0.994212712002, 6.734185324556, -0.01089847795, 6.736982527353, 5126.208070641012, -29.649748538075, 311.26556358339, -1.6220853963)], (83, (4782.614481589673, 4800.519050628717, 4601.43731862241, 4808.197423255117), (4829.010933599198, 4828.540668949043, 4828.05044395337, 4832.147609146688)), ((0, 0, 0, 0, 0, 83), ([], [], [], [], [], ['Check', 'FAIL', 'Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'append', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'checks', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'root', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'str', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong']), [('checks', 43, 4601.43731862241, 4832.147609146688), ('Check', 33, 4643.093669876573, 4831.760562390035), ('root', 23, 4689.401938590806, 4831.229985830496), ('append', 22, 4694.352110832676, 4831.164386182872), ('str', 21, 4699.369955560584, 4831.095660431813), ('FAIL', 19, 4709.621467984799, 4830.947529180672), ('WARN', 14, 4736.698770541404, 4830.492809024177), ('PASS', 13, 4742.404668784514, 4830.381722778387), ('group', 13, 4742.404668784514, 4830.381722778387), ('Path', 12, 4748.223699650047, 4830.26135865485)], [('Optional', 3, 4808.197423255117, 4828.05044395337), ('arg', 3, 4808.197423255117, 4828.05044395337), ('argv', 3, 4808.197423255117, 4828.05044395337), ('attrib', 3, 4808.197423255117, 4828.05044395337), ('base', 3, 4808.197423255117, 4828.05044395337), ('found', 3, 4808.197423255117, 4828.05044395337), ('join', 3, 4808.197423255117, 4828.05044395337), ('line', 3, 4808.197423255117, 4828.05044395337), ('m', 3, 4808.197423255117, 4828.05044395337), ('minimum', 3, 4808.197423255117, 4828.05044395337)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-arithmetic-coding inventory")
 if any("identifier-arithmetic-coding" in t for t in md_texts): p.append("md identifier-arithmetic-coding anchor divergence")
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
  self.assertTrue(problems(src,["identifier-arithmetic-coding"]))
if __name__=="__main__": unittest.main()
