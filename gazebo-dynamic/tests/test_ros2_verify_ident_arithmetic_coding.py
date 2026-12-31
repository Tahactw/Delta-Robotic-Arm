import ast,collections,math,os,unittest
# Distinct case-sensitively; arithmetic-coding ideal interval/cross-entropy/adaptive-regret.
# Hapax-removed model: hapax q=Perks floor 1/(V*(N+1)), others p_i/(1-V1/N), then renormalized by total.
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 2158.743334733479, 6.063885771723, -2158.743334733479, -649.846496694467, -6.063885771723, -1.825411507569, 2160.743334733479, 6.069503749251, 0.005617977528, 0.999074392609, 1.000926464933, 2160, 6.067415730337, 0.003529958614, 0.999418210525, 1.000582128151, 6.112359550562, 0.048473778839, 6.522471910112, 7), [(-17.256665266521, 0.992069547212, 17.256665266521), (-163.256665266521, 0.929691358628, 163.256665266521), (-333.256665266521, 0.86626939596, 333.256665266521), (-689.256665266521, 0.757985721465, 689.256665266521), (-15.256665266521, 0.992988664859, 15.256665266521), (-161.256665266521, 0.93055268507, 161.256665266521), (-331.256665266521, 0.867071964179, 331.256665266521), (-687.256665266521, 0.758687968656, 687.256665266521), (-16.0, 0.992647058824, 16.0), (-162, 0.93023255814, 162), (-332, 0.866773675762, 332), (-688, 0.758426966292, 688)], [(0.555731502602, 0.555731502602, 0.555731502602, -353.716372974302, 353.716372974302, 0.538843193326, 0.538843193326, 0.0), (0.000126291822, 0.000126291822, 0.000126291822, -353.716372974302, 353.716372974302, -0.016762017454, -0.016762017454, 0.0)], [(0.016876220703, 0.016891479492, -16.0, -337.716372974302), (0.01688830927, 0.016888309503, -32.0, -321.716372974302)], [(1, 0.016853932584, 0.02808988764, 0.022471910112, -6.475733430966, -1.949390006645, 6.475733430966, 6.475733430966, 8.475733430966, '000001011'), (2, 0.016885494256, 0.017043302613, 0.016964398435, -12.629538767045, -3.801870000282, 12.629538767045, 6.314769383523, 7.314769383523, '000001000101011'), (4, 0.016888308349, 0.01688831831, 0.016888313329, -26.581005628978, -8.001680009236, 26.581005628978, 6.645251407245, 7.145251407245, '00000100010100101100101011100'), (8, 0.016888309276, 0.016888309276, 0.016888309276, -49.532654637877, -14.910814810866, 49.532654637877, 6.191581829735, 6.441581829735, '0000010001010010110010101101000000000110111000000101'), (16, 0.016888309276, 0.016888309276, 0.016888309276, -92.445789552996, -27.828955628292, 92.445789552996, 5.777861847062, 5.902861847062, '0000010001010010110010101101000000000110111000000010111110000000'), (32, 0.016888309276, 0.016888309276, 0.016888309276, -175.049963566913, -52.695289773528, 175.049963566913, 5.470311361466, 5.532811361466, '0000010001010010110010101101000000000110111000000010111110000000'), (64, 0.016888309276, 0.016888309276, 0.016888309276, -353.716372974302, -106.479238222733, 353.716372974302, 5.526818327723, 5.558068327723, '0000010001010010110010101101000000000110111000000010111110000000'), (128, 0.016888309276, 0.016888309276, 0.016888309276, -740.83690649839, -223.014130750928, 740.83690649839, 5.787788332019, 5.803413332019, '0000010001010010110010101101000000000110111000000010111110000000')], [('errors', 23, 0.064606741573, 0.292134831461, 0.356741573034, 0.064606741573, 0.324438202247, 3.952171474909, 90.899943922916), ('append', 16, 0.044943820225, 0.129213483146, 0.174157303371, 0.044943820225, 0.151685393258, 4.475733430966, 71.611734895462), ('rel', 16, 0.044943820225, 0.654494382022, 0.699438202247, 0.044943820225, 0.676966292135, 4.475733430966, 71.611734895462), ('root', 15, 0.042134831461, 0.716292134831, 0.758426966292, 0.042134831461, 0.737359550562, 4.568842835358, 68.532642530368), ('str', 13, 0.036516853933, 0.848314606742, 0.884831460674, 0.036516853933, 0.866573033708, 4.775293712825, 62.078818266729), ('warnings', 13, 0.036516853933, 0.949438202247, 0.98595505618, 0.036516853933, 0.967696629213, 4.775293712825, 62.078818266729), ('REQUIRED', 11, 0.030898876404, 0.056179775281, 0.087078651685, 0.030898876404, 0.071629213483, 5.016301812329, 55.17931993562), ('ok', 9, 0.025280898876, 0.494382022472, 0.519662921348, 0.025280898876, 0.50702247191, 5.305808429524, 47.752275865717), ('sorted', 9, 0.025280898876, 0.820224719101, 0.845505617978, 0.025280898876, 0.832865168539, 5.305808429524, 47.752275865717), ('Path', 8, 0.022471910112, 0.033707865169, 0.056179775281, 0.022471910112, 0.044943820225, 5.475733430966, 43.805867447731)], [('ArgumentParser', 1, 0.002808988764, 0.0, 0.002808988764, 0.002808988764, 0.001404494382, 8.475733430966, 8.475733430966), ('JSONDecodeError', 1, 0.002808988764, 0.02808988764, 0.030898876404, 0.002808988764, 0.029494382022, 8.475733430966, 8.475733430966), ('OSError', 1, 0.002808988764, 0.030898876404, 0.033707865169, 0.002808988764, 0.032303370787, 8.475733430966, 8.475733430966), ('TemporaryDirectory', 1, 0.002808988764, 0.098314606742, 0.101123595506, 0.002808988764, 0.099719101124, 8.475733430966, 8.475733430966), ('__doc__', 1, 0.002808988764, 0.109550561798, 0.112359550562, 0.002808988764, 0.11095505618, 8.475733430966, 8.475733430966), ('__file__', 1, 0.002808988764, 0.112359550562, 0.115168539326, 0.002808988764, 0.113764044944, 8.475733430966, 8.475733430966), ('__name__', 1, 0.002808988764, 0.115168539326, 0.11797752809, 0.002808988764, 0.116573033708, 8.475733430966, 8.475733430966), ('action', 1, 0.002808988764, 0.11797752809, 0.120786516854, 0.002808988764, 0.119382022472, 8.475733430966, 8.475733430966), ('any', 1, 0.002808988764, 0.126404494382, 0.129213483146, 0.002808988764, 0.127808988764, 8.475733430966, 8.475733430966), ('argparse', 1, 0.002808988764, 0.174157303371, 0.176966292135, 0.002808988764, 0.175561797753, 8.475733430966, 8.475733430966)], [(6.090486964908, 2168.213359507317, 2170.213359507317, 0.026601193185, 0.026601193185, 1.004386822936, 9.470024773838, 1.0), (6.072779541313, 2161.909516707517, 2163.909516707517, 0.00889376959, 0.00889376959, 1.001466678286, 3.166181974039, 1.0), (6.063890871086, 2158.745150106482, 2160.745150106482, 5.099362e-06, 5.099362e-06, 1.00000084094, 0.001815373004, 1.0), (6.064023959801, 2158.792529689006, 2160.792529689006, 0.000138188077, 0.000138188077, 1.000022788701, 0.049194955528, 1.0), (6.069849766727, 2160.866516954864, 2162.866516954864, 0.005963995004, 0.005963995004, 1.000983526938, 2.123182221385, 1.0), (6.063885771723, 2158.743334733479, 2160.743334733479, -0.0, -0.0, 1.0, 0.0, 1.0), (6.100991966909, 2171.953140219475, 2173.953140219475, 0.037106195185, 0.037106195185, 1.00611921078, 13.209805485996, 1.0), (6.188065182944, 2202.951205128059, 2204.951205128059, 0.124179411221, 0.124179411221, 1.020478520852, 44.20787039458, 0.917525773196, 0.082474226804), (6.209077571776, 2210.431615552302, 2212.431615552302, 0.145191800053, 0.145191800053, 1.023943689825, 51.688280818824, 0.910112359551, 0.089887640449), (6.225049967117, 2216.117788293825, 2218.117788293825, 0.161164195394, 0.161164195394, 1.02657770965, 57.374453560347, 1.0), (6.188960004451, 2203.269761584501, 2205.269761584501, 0.125074232728, 0.125074232728, 1.020626086545, 44.526426851023, 1.0), (6.643856189775, 2365.212803559802, 2367.212803559802, 0.579970418051, 0.579970418051, 1.09564336135, 206.469468826323, 1.0), (6.063885771723, 2158.743334733479, 2160.743334733479, -0.0, -0.0, 1.0, 0.0, 1.0), (6.539073493826, 2327.910163802103, 2329.910163802103, 0.475187722103, 0.475187722103, 1.078363567519, 169.166829068624, 1.0), (6.482205063228, 2307.665002509239, 2309.665002509239, 0.418319291505, 0.418319291505, 1.068985351514, 148.92166777576, 1.0), (6.230561101057, 2218.079751976188, 2220.079751976188, 0.166675329333, 0.166675329333, 1.027486554927, 59.33641724271, 1.0), (6.100688994542, 2171.845282056905, 2173.845282056905, 0.036803222819, 0.036803222819, 1.006069247378, 13.101947323426, 1.0), (6.098177542495, 2170.951205128059, 2172.951205128059, 0.034291770771, 0.034291770771, 1.005655081916, 12.20787039458, 1.0)], 0.5979897507806657, [(32, 1.212777154345, 0.912705753784), (68, 0.996126946457, 0.912705753784)], ([(0.1, 2463.886604243356, 6.9210297872, 305.143269509877, 0.857144015477, 1.141352269443, 6.093982749369, 0.063114754098, 0.0, 0.0), (0.5, 2328.915438150139, 6.541897298175, 170.17210341666, 0.478011526451, 1.078829243235, 6.192358776717, 0.057881773399, -134.971166093217, 0.945220220013), (1.0, 2300.177653059572, 6.461173182752, 141.434318326093, 0.397287411028, 1.065516968159, 6.280665752874, 0.052631578947, -28.737785090567, 0.987660442874), (2.0, 2290.96417461499, 6.435292625323, 132.220839881511, 0.3714068536, 1.061248985812, 6.392381319539, 0.044964028777, -9.213478444582, 0.995994449197), (0.01, 2752.756713351132, 7.732462677953, 594.013378617653, 1.668576906229, 1.275166282652, 6.067015441135, 0.064453781513, 461.792538736142, 1.201571261503)], [(1, 6.643856189775, 6.643856189775, 6.475733430966, 0.168122758808), (2, 13.316281531746, 6.658140765873, 12.629538767045, 0.686742764701), (4, 25.159679203729, 6.289919800932, 26.581005628978, -1.421326425249), (8, 52.33617135564, 6.542021419455, 49.532654637877, 2.803516717763), (16, 103.113379878052, 6.444586242378, 92.445789552996, 10.667590325056), (32, 191.975911011836, 5.99924721912, 175.049963566913, 16.925947444923), (64, 382.031995556043, 5.969249930563, 353.716372974302, 28.315622581741), (128, 764.656591989707, 5.97387962492, 740.83690649839, 23.819685491317)]), [(6.12324929972, 0.059363527997, 1.009789684409, 6.074688480582, 0.010802708859, 0.048560819138, 8), (6.101408450704, 0.037522678981, 1.006187893439, 6.053033618081, -0.010852153643, 0.048374832624, 8)], ['EXPECTED_SUBSCRIBE', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'REQUIRED', 'read', 'root', 'Path', 'rel'], ['errors', 'error', 'errors', 'print', 'error', 'print', '__name__', 'exit', 'sys', 'main'], (4.236764789041, 4.521033014776, 4.85203026392, 3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.048473778839, 1.007993847619, -0.429537747613, 0.934340493585, 0.649028761547), (0.458586138389, 1.075625787763, -0.019425388062, 0.997030618615, 6.140135978523), (0.936114228277, 1.154375307108, 0.458102701825, 1.070025969676, 12.533890957192), (-0.552504742093, 0.908886024095, -1.030516268544, 0.842474404355, -7.397638003508), (0.209358937095, 1.034525541044, -0.268652589356, 0.958933536081, 2.803164410067), (-0.200160245632, 0.96699142214, -0.678171772084, 0.896334084567, -2.68000059922), (0.185427390534, 1.030578971556, -0.292584135917, 0.955275339465, 2.48273834883), (0.105689165948, 1.017429280486, -0.372322360503, 0.943086486453, 1.415101321329), (0.0, 1.0, -0.478011526451, 0.926930750413, 0.0), (0.132422115864, 1.021837831524, -0.345589410587, 0.947172907975, 1.773036142836), (-0.386176480156, 0.936315343875, -0.864188006607, 0.867899484321, -5.170623142241), (0.323094682086, 1.05328178898, -0.154916844365, 0.976319279056, 4.326003592074), (-0.179917979484, 0.970329589597, -0.657929505935, 0.899428334633, -2.408971328464), (0.068375938267, 1.011275927819, -0.409635588185, 0.937382754648, 0.915504249847), (-0.03606102124, 0.994053149647, -0.514072547691, 0.921418431953, -0.482830934911), (-0.165055669796, 0.972780544356, -0.643067196247, 0.901700199967, -2.209975774957), (0.194371837518, 1.03205400709, -0.283639688933, 0.956642595259, 2.602498010404), (0.20059945091, 1.033081007536, -0.277412075541, 0.957594553553, 2.685881239524), (0.182542676731, 1.030103251216, -0.295468849721, 0.954834379653, 2.444114122042), (0.286619376895, 1.047266618747, -0.191392149556, 0.970743632798, 3.837625695358), (0.23295597089, 1.038416945777, -0.245055555561, 0.962540598791, 3.119111587846), (0.300947414782, 1.049629466338, -0.177064111669, 0.972933828888, 4.029467736727), (-5.989199129604, 0.012316630776, -6.467210656056, 0.011416663808, -80.191034965426), (0.283846761709, 1.046809384674, -0.194164764742, 0.970319808476, 3.80050238779), (-6.032763373653, 0.005132418261, -6.510774900105, 0.00475739631, -80.774328614906), (-4.652313128904, 0.232783514723, -5.130324655356, 0.215774197986, -62.291100482196), (-0.529216437397, 0.912726516079, -1.007227963848, 0.846034274471, -7.085824484574), (-5.970677946048, 0.015370973198, -6.448689472499, 0.014247827721, -79.94304974302)], [(55.363120125424, 1.827578215845, 55.102106709375, 1.820475309047), (53.768917226873, 1.803747774434, 53.507903810824, 1.796737484961), (64.253372458864, 1.960471361098, 63.992359042815, 1.952851963342), (114.682513718101, 2.71429554325, 114.421500302052, 2.703746397885), (80.511444023072, 2.203500038451, 80.250430607023, 2.19493610654), (54.102250560206, 1.808730503093, 53.841237144158, 1.801700848179), (54.102250560206, 1.808730503093, 53.841237144158, 1.801700848179), (65.012362919757, 1.971816891662, 64.751349503708, 1.964153399352), (74.026225872756, 2.106557791445, 73.765212456707, 2.098370626854), (48.870747454563, 1.730529021736, 48.609734038515, 1.723803297909), (42.978793770083, 1.642455002298, 42.717780354034, 1.636071579307), (-50.046486925309, 0.251895805996, -50.307500341358, 0.25091680963), (-61.597760039762, 0.079225227222, -61.858773455811, 0.078917317334), (-66.616850563389, 0.004198928645, -66.877863979438, 0.004182609453)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 0.125639516948, 8.475733430966), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 0.159298112143, 7.475733430966), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 0.134065210261, 6.890770930245), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 0.119990798846, 6.475733430966), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 0.099772484898, 6.153805336079), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 0.016372778094, 5.890770930245), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 0.036760877427, 5.668378508909), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 0.040584600071, 5.475733430966), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 0.044240809083, 5.305808429524), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 0.223274812229, 4.57705291574)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 0.002808988764, 0.016853932584, 6.153805336079, 0.059908607, 0.014253212128, 2152.436574893054, -6.306759840425, 0.997078504082, 6.063201619417, -0.000684152306, 6.068835422234, 2322.423585053807, -6.491853096332, 169.987010160753, -0.185093255907, 2120.811728110779, -37.9316066227, 0.982428848297, 6.042198655586, -0.021687116137, 6.047896661284, 2289.015129208281, -39.900308941858, 168.203401097502, -1.968702319159), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 0.016853932584, 0.02808988764, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974422, -6.854423175717, 169.988968057968, -0.183135358692, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639247, -33.424575510892, 168.388699569477, -1.783403847183), ('Path', 8, 0.022471910112, 0.033707865169, 0.056179775281, 5.475733430966, 0.085291891892, 0.020292300035, 2153.175449964213, -5.567884769265, 0.997420775004, 6.065282957646, 0.001397185922, 6.070916760463, 2323.160550647974, -5.754887502165, 169.98510068376, -0.1870027329, 2103.526569864799, -55.21676486868, 0.974421801805, 6.044616580071, -0.019269191652, 6.050363706508, 2271.166592483578, -57.748845666561, 167.640022618779, -2.532080797881), ('REQUIRED', 11, 0.030898876404, 0.056179775281, 0.087078651685, 5.016301812329, 0.107436488872, 0.025560852487, 2153.661401274754, -5.081933458725, 0.997645883428, 6.066651834577, 0.002766062854, 6.072285637394, 2323.645977475143, -5.269460674996, 169.984576200389, -0.187527216271, 2087.94211143906, -70.801223294419, 0.967202574685, 6.052006120113, -0.01187965161, 6.057803221562, 2255.011707830859, -73.90373031928, 167.069596391799, -3.102507024861), ('_', 3, 0.008426966292, 0.101123595506, 0.109550561798, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147252, -7.339850002887, 169.993766226472, -0.178337190188, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894706, -26.582674255433, 168.571539318375, -1.600564098285), ('append', 16, 0.044943820225, 0.129213483146, 0.174157303371, 4.475733430966, 0.139431101511, 0.033172880603, 2154.223575484489, -4.519759248989, 0.997906300774, 6.0682354239, 0.004349652177, 6.073869226717, 2324.207856362751, -4.707581787388, 169.984280878262, -0.187822538398, 2064.57515159626, -94.168183137219, 0.956378240237, 6.072279857636, 0.008394085913, 6.078162210577, 2230.681895361589, -98.23354278855, 166.106743765329, -4.065359651331), ('args', 4, 0.011235955056, 0.176966292135, 0.188202247191, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974423, -6.854423175716, 169.98896805797, -0.18313535869, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639245, -33.424575510894, 168.388699569476, -1.783403847185), ('artifacts', 4, 0.011235955056, 0.188202247191, 0.199438202247, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974422, -6.854423175717, 169.988968057968, -0.183135358692, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639247, -33.424575510892, 168.388699569477, -1.783403847183), ('base', 5, 0.01404494382, 0.199438202247, 0.213483146067, 6.153805336079, 0.059908607, 0.014253212128, 2152.436574893054, -6.306759840425, 0.997078504082, 6.063201619417, -0.000684152306, 6.068835422234, 2322.423585053807, -6.491853096332, 169.987010160753, -0.185093255907, 2120.811728110779, -37.9316066227, 0.982428848297, 6.042198655586, -0.021687116137, 6.047896661284, 2289.01512920828, -39.900308941859, 168.203401097501, -1.968702319159), ('bool', 3, 0.008426966292, 0.213483146067, 0.22191011236, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147252, -7.339850002887, 169.993766226472, -0.178337190188, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894706, -26.582674255433, 168.571539318375, -1.600564098286), ('check', 5, 0.01404494382, 0.227528089888, 0.241573033708, 6.153805336079, 0.059908607, 0.014253212128, 2152.436574893054, -6.306759840425, 0.997078504082, 6.063201619417, -0.000684152306, 6.068835422234, 2322.423585053806, -6.491853096333, 169.987010160753, -0.185093255908, 2120.811728110779, -37.9316066227, 0.982428848297, 6.042198655586, -0.021687116137, 6.047896661284, 2289.015129208282, -39.900308941857, 168.203401097503, -1.968702319157), ('documented', 3, 0.008426966292, 0.261235955056, 0.269662921348, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147252, -7.339850002887, 169.993766226472, -0.178337190188, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894706, -26.582674255433, 168.571539318375, -1.600564098286), ('dst', 3, 0.008426966292, 0.269662921348, 0.27808988764, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147251, -7.339850002887, 169.993766226471, -0.178337190189, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894705, -26.582674255434, 168.571539318374, -1.600564098286), ('errors', 23, 0.064606741573, 0.292134831461, 0.356741573034, 3.952171474909, 0.176986066975, 0.04210780525, 2154.761363797908, -3.981970935571, 0.998155421781, 6.069750320557, 0.005864548834, 6.075384123374, 2324.745513148694, -4.169925001444, 169.984149350787, -0.187954065873, 2035.757154533483, -122.986180199996, 0.943028808371, 6.113384848449, 0.049499076726, 6.119390854455, 2200.492124502581, -128.423313647558, 164.734969969098, -5.437133447562), ('failures', 5, 0.01404494382, 0.370786516854, 0.384831460674, 6.153805336079, 0.059908607, 0.014253212128, 2152.436574893054, -6.306759840425, 0.997078504082, 6.063201619417, -0.000684152306, 6.068835422234, 2322.423585053807, -6.491853096332, 169.987010160753, -0.185093255907, 2120.811728110779, -37.9316066227, 0.982428848297, 6.042198655586, -0.021687116137, 6.047896661284, 2289.01512920828, -39.900308941859, 168.203401097501, -1.96870231916), ('findall', 3, 0.008426966292, 0.384831460674, 0.393258426966, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147251, -7.339850002887, 169.993766226471, -0.178337190189, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894706, -26.582674255433, 168.571539318375, -1.600564098285), ('list', 7, 0.019662921348, 0.418539325843, 0.438202247191, 5.668378508909, 0.077256022676, 0.018380438714, 2152.968643868693, -5.774690864785, 0.997324975706, 6.064700405264, 0.000814633541, 6.070334208081, 2322.954099770505, -5.961338379634, 169.985455901812, -0.186647514848, 2109.065763711013, -49.677571022466, 0.976987736234, 6.043168377395, -0.020717394328, 6.048899036421, 2276.89451293814, -52.020925211999, 167.828749227127, -2.343354189533), ('main', 5, 0.01404494382, 0.446629213483, 0.460674157303, 6.153805336079, 0.059908607, 0.014253212128, 2152.436574893054, -6.306759840425, 0.997078504082, 6.063201619417, -0.000684152306, 6.068835422234, 2322.423585053807, -6.491853096332, 169.987010160753, -0.185093255907, 2120.811728110779, -37.9316066227, 0.982428848297, 6.042198655586, -0.021687116137, 6.047896661284, 2289.01512920828, -39.900308941859, 168.203401097501, -1.968702319159), ('missing', 4, 0.011235955056, 0.460674157303, 0.47191011236, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974424, -6.854423175715, 169.988968057971, -0.183135358689, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639247, -33.424575510892, 168.388699569477, -1.783403847183), ('name', 4, 0.011235955056, 0.474719101124, 0.48595505618, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974422, -6.854423175717, 169.988968057968, -0.183135358692, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639248, -33.424575510891, 168.388699569478, -1.783403847182), ('needle', 3, 0.008426966292, 0.48595505618, 0.494382022472, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147252, -7.339850002887, 169.993766226472, -0.178337190188, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894705, -26.582674255434, 168.571539318374, -1.600564098287), ('ok', 9, 0.025280898876, 0.494382022472, 0.519662921348, 5.305808429524, 0.092975717364, 0.022120404542, 2153.356259431598, -5.387075301881, 0.997504531819, 6.065792280089, 0.001906508366, 6.071426082906, 2323.341122893616, -5.574315256523, 169.984863462018, -0.187239954642, 2098.172331167078, -60.571003566401, 0.971941544605, 6.046606141692, -0.017279630031, 6.052369830453, 2265.622878269123, -63.292559881016, 167.450547102045, -2.721556314616), ('parser', 4, 0.011235955056, 0.530898876404, 0.542134831461, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974423, -6.854423175716, 169.98896805797, -0.18313535869, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639245, -33.424575510894, 168.388699569476, -1.783403847185), ('path', 8, 0.022471910112, 0.547752808989, 0.570224719101, 5.475733430966, 0.085291891892, 0.020292300035, 2153.175449964213, -5.567884769265, 0.997420775004, 6.065282957646, 0.001397185922, 6.070916760463, 2323.160550647973, -5.754887502166, 169.985100683759, -0.187002732901, 2103.526569864799, -55.21676486868, 0.974421801805, 6.044616580071, -0.019269191652, 6.050363706508, 2271.166592483578, -57.748845666561, 167.640022618779, -2.532080797881), ('print', 7, 0.019662921348, 0.575842696629, 0.595505617978, 5.668378508909, 0.077256022676, 0.018380438714, 2152.968643868693, -5.774690864785, 0.997324975706, 6.064700405264, 0.000814633541, 6.070334208081, 2322.954099770505, -5.961338379634, 169.985455901812, -0.186647514848, 2109.065763711013, -49.677571022466, 0.976987736234, 6.043168377395, -0.020717394328, 6.048899036421, 2276.89451293814, -52.020925211999, 167.828749227127, -2.343354189533), ('published', 3, 0.008426966292, 0.595505617978, 0.60393258427, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147251, -7.339850002887, 169.993766226471, -0.178337190189, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894706, -26.582674255433, 168.571539318375, -1.600564098286), ('rcl_hits', 4, 0.011235955056, 0.60393258427, 0.615168539326, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974423, -6.854423175716, 169.988968057969, -0.183135358691, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639247, -33.424575510892, 168.388699569477, -1.783403847183), ('re', 5, 0.01404494382, 0.615168539326, 0.629213483146, 6.153805336079, 0.059908607, 0.014253212128, 2152.436574893054, -6.306759840425, 0.997078504082, 6.063201619417, -0.000684152306, 6.068835422234, 2322.423585053807, -6.491853096332, 169.987010160753, -0.185093255907, 2120.811728110779, -37.9316066227, 0.982428848297, 6.042198655586, -0.021687116137, 6.047896661284, 2289.015129208281, -39.900308941858, 168.203401097502, -1.968702319158), ('read', 6, 0.016853932584, 0.629213483146, 0.64606741573, 5.890770930245, 0.068817493173, 0.016372778094, 2152.727068948507, -6.016265784971, 0.99721307036, 6.064019912531, 0.000134140808, 6.069653715348, 2322.713091671002, -6.202346479137, 169.986022722495, -0.186080694165, 2114.815897455083, -43.927437278396, 0.979651384872, 6.042331135586, -0.021554636137, 6.0480454213, 2282.832509133989, -46.08292901615, 168.016611678906, -2.155491737754), ('read_text', 3, 0.008426966292, 0.64606741573, 0.654494382022, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147251, -7.339850002887, 169.993766226471, -0.178337190189, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894707, -26.582674255432, 168.571539318376, -1.600564098284), ('rel', 16, 0.044943820225, 0.654494382022, 0.699438202247, 4.475733430966, 0.139431101511, 0.033172880603, 2154.223575484489, -4.519759248989, 0.997906300774, 6.0682354239, 0.004349652177, 6.073869226717, 2324.207856362751, -4.707581787388, 169.984280878262, -0.187822538398, 2064.57515159626, -94.168183137219, 0.956378240237, 6.072279857636, 0.008394085913, 6.078162210577, 2230.681895361589, -98.23354278855, 166.10674376533, -4.065359651331), ('replace', 3, 0.008426966292, 0.702247191011, 0.710674157303, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147252, -7.339850002887, 169.993766226472, -0.178337190188, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894705, -26.582674255434, 168.571539318374, -1.600564098287), ('root', 15, 0.042134831461, 0.716292134831, 0.758426966292, 4.568842835358, 0.133435977377, 0.031746545051, 2154.127324443938, -4.616010289541, 0.997861714167, 6.067964294208, 0.004078522485, 6.073598097025, 2324.111641047493, -4.803797102646, 169.984316603555, -0.187786813106, 2069.032716040811, -89.710618692667, 0.958443128811, 6.067544621821, 0.003658850097, 6.07340972446, 2235.333178569264, -93.582259580875, 166.300462528452, -3.871640888208), ('s', 5, 0.01404494382, 0.76404494382, 0.77808988764, 6.153805336079, 0.059908607, 0.014253212128, 2152.436574893054, -6.306759840425, 0.997078504082, 6.063201619417, -0.000684152306, 6.068835422234, 2322.423585053807, -6.491853096332, 169.987010160753, -0.185093255907, 2120.811728110779, -37.9316066227, 0.982428848297, 6.042198655586, -0.021687116137, 6.047896661284, 2289.015129208281, -39.900308941858, 168.203401097502, -1.968702319159), ('sdf', 4, 0.011235955056, 0.77808988764, 0.789325842697, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974422, -6.854423175717, 169.988968057968, -0.183135358692, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639247, -33.424575510892, 168.388699569477, -1.783403847183), ('self_test', 3, 0.008426966292, 0.794943820225, 0.803370786517, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147252, -7.339850002887, 169.993766226472, -0.178337190189, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894706, -26.582674255433, 168.571539318375, -1.600564098285), ('set', 3, 0.008426966292, 0.803370786517, 0.811797752809, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147251, -7.339850002887, 169.993766226471, -0.178337190189, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894706, -26.582674255433, 168.571539318375, -1.600564098285), ('shutil', 3, 0.008426966292, 0.811797752809, 0.820224719101, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147252, -7.339850002887, 169.993766226472, -0.178337190188, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894705, -26.582674255434, 168.571539318374, -1.600564098287), ('sorted', 9, 0.025280898876, 0.820224719101, 0.845505617978, 5.305808429524, 0.092975717364, 0.022120404542, 2153.356259431598, -5.387075301881, 0.997504531819, 6.065792280089, 0.001906508366, 6.071426082906, 2323.341122893615, -5.574315256524, 169.984863462017, -0.187239954643, 2098.172331167078, -60.571003566401, 0.971941544605, 6.046606141692, -0.017279630031, 6.052369830453, 2265.622878269123, -63.292559881016, 167.450547102045, -2.721556314615), ('str', 13, 0.036516853933, 0.848314606742, 0.884831460674, 4.775293712825, 0.120870106332, 0.028756924118, 2153.913100745797, -4.830233987681, 0.997762478795, 6.067360847171, 0.003475075448, 6.072994649988, 2323.897516242139, -5.017921908, 169.984415496342, -0.187687920318, 2078.25616444255, -80.487170290929, 0.962715729565, 6.05905587301, -0.004829898713, 6.0648867768, 2244.942357307406, -83.973080842733, 166.686192864857, -3.485910551803), ('subscribed', 3, 0.008426966292, 0.884831460674, 0.893258426966, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147251, -7.339850002887, 169.993766226471, -0.178337190189, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894706, -26.582674255433, 168.571539318375, -1.600564098286), ('target', 3, 0.008426966292, 0.904494382022, 0.912921348315, 6.890770930245, 0.040249874513, 0.009576086447, 2151.58182192078, -7.161512812698, 0.996682554754, 6.060793864566, -0.003091907158, 6.066427667382, 2321.575588147253, -7.339850002886, 169.993766226473, -0.178337190187, 2133.761224576331, -24.982110157147, 0.988427475488, 6.044649361406, -0.019236410317, 6.050315083786, 2302.332763894705, -26.582674255434, 168.571539318374, -1.600564098287), ('tmp', 4, 0.011235955056, 0.921348314607, 0.932584269663, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974422, -6.854423175717, 169.988968057968, -0.183135358692, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639247, -33.424575510892, 168.388699569477, -1.783403847183), ('warnings', 13, 0.036516853933, 0.949438202247, 0.98595505618, 4.775293712825, 0.120870106332, 0.028756924118, 2153.913100745797, -4.830233987681, 0.997762478795, 6.067360847171, 0.003475075448, 6.072994649988, 2323.89751624214, -5.017921907999, 169.984415496343, -0.187687920318, 2078.25616444255, -80.487170290929, 0.962715729565, 6.05905587301, -0.004829898713, 6.0648867768, 2244.942357307405, -83.973080842734, 166.686192864855, -3.485910551805), ('work', 4, 0.011235955056, 0.98595505618, 0.997191011236, 6.475733430966, 0.050434116514, 0.011999079885, 2152.072046916453, -6.671287817025, 0.996909642888, 6.062174780046, -0.001710991677, 6.067808582863, 2322.061014974423, -6.854423175716, 169.988968057969, -0.183135358691, 2127.10216306977, -31.641171663709, 0.985342782, 6.042903872357, -0.020981899366, 6.048585690539, 2295.490862639246, -33.424575510893, 168.388699569477, -1.783403847184)], (45, (2109.582796729913, 2121.038277298047, 2029.693268761759, 2127.697338804608), (2146.391074622977, 2146.00816114473, 2145.517936149057, 2148.697478026184)), ((0, 0, 0, 0, 0, 45), ([], [], [], [], [], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work']), [('errors', 23, 2029.693268761759, 2148.697478026184), ('append', 16, 2058.511265824537, 2148.159689712766), ('rel', 16, 2058.511265824537, 2148.159689712766), ('root', 15, 2062.968830269088, 2148.063438672215), ('str', 13, 2072.192278670826, 2147.849214974074), ('warnings', 13, 2072.192278670826, 2147.849214974074), ('REQUIRED', 11, 2081.878225667337, 2147.597515503031), ('ok', 9, 2092.108445395355, 2147.292373659875), ('sorted', 9, 2092.108445395355, 2147.292373659875), ('Path', 8, 2097.462684093075, 2147.11156419249)], [('_', 3, 2127.697338804608, 2145.517936149057), ('bool', 3, 2127.697338804608, 2145.517936149057), ('documented', 3, 2127.697338804608, 2145.517936149057), ('dst', 3, 2127.697338804608, 2145.517936149057), ('findall', 3, 2127.697338804608, 2145.517936149057), ('needle', 3, 2127.697338804608, 2145.517936149057), ('published', 3, 2127.697338804608, 2145.517936149057), ('read_text', 3, 2127.697338804608, 2145.517936149057), ('replace', 3, 2127.697338804608, 2145.517936149057), ('self_test', 3, 2127.697338804608, 2145.517936149057)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-arithmetic-coding inventory")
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
