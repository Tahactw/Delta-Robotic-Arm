import ast,collections,math,os,unittest
# Distinct case-sensitively; arithmetic-coding ideal interval/cross-entropy/adaptive-regret.
# Hapax-removed model: hapax q=Perks floor 1/(V*(N+1)), others p_i/(1-V1/N), then renormalized by total.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 3146.533923649699, 6.680539116029, -3146.533923649699, -947.201093392839, -6.680539116029, -2.011042661131, 3148.533923649699, 6.68478540053, 0.004246284501, 0.999364783722, 1.000635620034, 3148, 6.683651804671, 0.003112688642, 0.999534283243, 1.00046593375, 6.700636942675, 0.020097826646, 7.04033970276, 8), [(-9.466076350301, 0.997000609521, 9.466076350301), (-169.466076350301, 0.948894428121, 169.466076350301), (-621.466076350301, 0.835067389504, 621.466076350301), (-621.466076350301, 0.835067389504, 621.466076350301), (-7.466076350301, 0.997634323083, 7.466076350301), (-167.466076350301, 0.94949756443, 167.466076350301), (-619.466076350301, 0.835598175066, 619.466076350301), (-619.466076350301, 0.835598175066, 619.466076350301), (-8.0, 0.997465145754, 8.0), (-168, 0.94933655006, 168), (-620, 0.835456475584, 620), (-620, 0.835456475584, 620)], [(0.93891527195, 0.93891527195, 0.93891527195, -452.169028194485, 452.169028194485, 0.561812575479, 0.561812575479, 0.0), (5.371095e-06, 5.371095e-06, 5.371095e-06, -452.169028194485, 452.169028194485, -0.377097325376, -0.377097325376, 0.0)], [(0.377090454102, 0.377105712891, -16.0, -436.169028194485), (0.377102696337, 0.37710269657, -32.0, -420.169028194485)], [(1, 0.375796178344, 0.377919320594, 0.376857749469, -8.879583249613, -2.673020907129, 8.879583249613, 8.879583249613, 10.879583249613, '01100000011'), (2, 0.377067359054, 0.377107928652, 0.377087643853, -14.589241497783, -4.391799304818, 14.589241497783, 7.294620748892, 8.294620748892, '01100000100010001'), (4, 0.37710269636, 0.377102696543, 0.377102696452, -32.348407997009, -9.737841119076, 32.348407997009, 8.087101999252, 8.587101999252, '01100000100010011100110101100100011'), (8, 0.377102696472, 0.377102696472, 0.377102696472, -60.789925398409, -18.299590979097, 60.789925398409, 7.598740674801, 7.848740674801, '011000001000100111001101011001001001010001000010101100001110111'), (16, 0.377102696472, 0.377102696472, 0.377102696472, -118.164813297539, -35.571153234593, 118.164813297539, 7.385300831096, 7.510300831096, '0110000010001001110011010110010010010100010000101011000011101010'), (32, 0.377102696472, 0.377102696472, 0.377102696472, -232.499551596521, -69.989339008978, 232.499551596521, 7.265610987391, 7.328110987391, '0110000010001001110011010110010010010100010000101011000011101010'), (64, 0.377102696472, 0.377102696472, 0.377102696472, -452.169028194485, -136.116440596772, 452.169028194485, 7.065141065539, 7.096391065539, '0110000010001001110011010110010010010100010000101011000011101010'), (128, 0.377102696472, 0.377102696472, 0.377102696472, -897.285918765634, -270.10997623537, 897.285918765634, 7.010046240357, 7.025671240357, '0110000010001001110011010110010010010100010000101011000011101010')], [('r', 18, 0.03821656051, 0.704883227176, 0.743099787686, 0.03821656051, 0.723991507431, 4.70965824817, 84.773848467068), ('rows', 18, 0.03821656051, 0.749469214437, 0.787685774947, 0.03821656051, 0.768577494692, 4.70965824817, 84.773848467068), ('x', 18, 0.03821656051, 0.96178343949, 1.0, 0.03821656051, 0.980891719745, 4.70965824817, 84.773848467068), ('_', 15, 0.031847133758, 0.084925690021, 0.116772823779, 0.031847133758, 0.1008492569, 4.972692654004, 74.590389810064), ('p', 12, 0.025477707006, 0.566878980892, 0.592356687898, 0.025477707006, 0.579617834395, 5.294620748892, 63.5354489867), ('axes', 9, 0.019108280255, 0.167728237792, 0.186836518047, 0.019108280255, 0.177282377919, 5.70965824817, 51.386924233534), ('col', 9, 0.019108280255, 0.210191082803, 0.229299363057, 0.019108280255, 0.21974522293, 5.70965824817, 51.386924233534), ('path', 9, 0.019108280255, 0.59872611465, 0.617834394904, 0.019108280255, 0.608280254777, 5.70965824817, 51.386924233534), ('t', 9, 0.019108280255, 0.872611464968, 0.891719745223, 0.019108280255, 0.882165605096, 5.70965824817, 51.386924233534), ('ki', 8, 0.016985138004, 0.418259023355, 0.435244161359, 0.016985138004, 0.426751592357, 5.879583249613, 47.036665996902)], [('ArgumentParser', 1, 0.002123142251, 0.0, 0.002123142251, 0.002123142251, 0.001061571125, 8.879583249613, 8.879583249613), ('DictReader', 1, 0.002123142251, 0.019108280255, 0.021231422505, 0.002123142251, 0.02016985138, 8.879583249613, 8.879583249613), ('FeedforwardParams', 1, 0.002123142251, 0.025477707006, 0.027600849257, 0.002123142251, 0.026539278132, 8.879583249613, 8.879583249613), ('TorqueController', 1, 0.002123142251, 0.082802547771, 0.084925690021, 0.002123142251, 0.083864118896, 8.879583249613, 8.879583249613), ('__file__', 1, 0.002123142251, 0.116772823779, 0.11889596603, 0.002123142251, 0.117834394904, 8.879583249613, 8.879583249613), ('__name__', 1, 0.002123142251, 0.11889596603, 0.12101910828, 0.002123142251, 0.119957537155, 8.879583249613, 8.879583249613), ('action', 1, 0.002123142251, 0.127388535032, 0.129511677282, 0.002123142251, 0.128450106157, 8.879583249613, 8.879583249613), ('alpha', 1, 0.002123142251, 0.133757961783, 0.135881104034, 0.002123142251, 0.134819532909, 8.879583249613, 8.879583249613), ('append', 1, 0.002123142251, 0.144373673036, 0.146496815287, 0.002123142251, 0.145435244161, 8.879583249613, 8.879583249613), ('argparse', 1, 0.002123142251, 0.146496815287, 0.148619957537, 0.002123142251, 0.147558386412, 8.879583249613, 8.879583249613)], [(6.708484665527, 3159.696277463279, 3161.696277463279, 0.027945549498, 0.027945549498, 1.00418312789, 13.16235381358, 1.0), (6.690033076862, 3151.005579201826, 3153.005579201826, 0.009493960833, 0.009493960833, 1.001421136927, 4.471655552127, 1.0), (6.680541694943, 3146.535138318266, 3148.535138318266, 2.578914e-06, 2.578914e-06, 1.000000386034, 0.001214668567, 1.0), (6.680653385649, 3146.58774464085, 3148.58774464085, 0.00011426962, 0.00011426962, 1.00001710485, 0.053820991151, 1.0), (6.685866592639, 3149.043165133064, 3151.043165133064, 0.00532747661, 0.00532747661, 1.000797462079, 2.509241483365, 1.0), (6.680539116029, 3146.533923649699, 3148.533923649699, 0.0, 0.0, 1.0, 0.0, 1.0), (6.73352339106, 3171.489517189133, 3173.489517189133, 0.052984275031, 0.052984275031, 1.007931137609, 24.955593539434, 1.0), (6.831623002663, 3217.694434254387, 3219.694434254387, 0.151083886634, 0.151083886634, 1.02261552309, 71.160510604688, 0.900573613767, 0.099426386233), (6.855534335916, 3228.956672216408, 3230.956672216408, 0.174995219887, 0.174995219887, 1.026194775129, 82.422748566709, 0.889596602972, 0.110403397028), (6.832364027016, 3218.043456724352, 3220.043456724352, 0.151824910987, 0.151824910987, 1.022726445927, 71.509533074654, 1.0), (6.796803542467, 3201.294468501834, 3203.294468501834, 0.116264426438, 0.116264426438, 1.017403449694, 54.760544852135, 1.0), (7.199672344836, 3391.045674417928, 3393.045674417928, 0.519133228807, 0.519133228807, 1.077708283687, 244.511750768229, 1.0), (6.680539116029, 3146.533923649699, 3148.533923649699, 0.0, 0.0, 1.0, 0.0, 1.0), (7.326682756761, 3450.867578434459, 3452.867578434459, 0.646143640732, 0.646143640732, 1.096720284023, 304.33365478476, 1.0), (7.029266634302, 3310.784584756334, 3312.784584756334, 0.348727518273, 0.348727518273, 1.052200505411, 164.250661106635, 1.0), (6.79784859492, 3201.786688207265, 3203.786688207265, 0.117309478891, 0.117309478891, 1.017559882047, 55.252764557566, 1.0), (6.704869047743, 3157.993321486983, 3159.993321486983, 0.024329931714, 0.024329931714, 1.003641911422, 11.459397837284, 1.0), (6.721219605636, 3165.694434254387, 3167.694434254387, 0.040680489607, 0.040680489607, 1.006089402202, 19.160510604688, 1.0)], 0.589523980963135, [(52, 1.171933999191, 0.92789488133), (95, 1.016847175082, 0.92789488133)], ([(0.1, 3588.22600674385, 7.618314239371, 441.692083094151, 0.937775123342, 1.14037416847, 6.710435521385, 0.037265801935, 0.0, 0.0), (0.5, 3387.269245859233, 7.191654449807, 240.735322209534, 0.511115333778, 1.076508096862, 6.806248968939, 0.033976124885, -200.956760884616, 0.943995511847), (1.0, 3342.251190110776, 7.096074713611, 195.717266461077, 0.415535597582, 1.062200907796, 6.889658707735, 0.03074433657, -45.018055748457, 0.986709631718), (2.0, 3323.866080328163, 7.057040510251, 177.332156678464, 0.376501394222, 1.056357935742, 6.991362039734, 0.02614379085, -18.385109782613, 0.994499183713), (0.006802721088, 4092.232574988243, 8.688391878956, 945.698651338544, 2.007852762927, 1.300552504529, 6.682665765416, 0.038150005765, 768.36649466008, 1.231166501926)], [(1, 7.199672344836, 7.199672344836, 8.879583249613, -1.679910904776), (2, 14.418840865299, 7.209420432649, 14.589241497783, -0.170400632485), (4, 28.914633447316, 7.228658361829, 32.348407997009, -3.433774549693), (8, 56.54421593416, 7.06802699177, 60.789925398409, -4.245709464249), (16, 115.815147435831, 7.238446714739, 118.164813297539, -2.349665861708), (32, 227.503463180482, 7.10948322439, 232.499551596521, -4.996088416039), (64, 426.094210129173, 6.657722033268, 452.169028194485, -26.074818065311), (128, 879.972893702373, 6.87478823205, 897.285918765634, -17.313025063261)]), [(6.709745762712, 0.029206646683, 1.004371899659, 6.688257907587, 0.007718791557, 0.021487855125, 9), (6.693617021277, 0.013077905248, 1.001957612256, 6.672793995676, -0.007745120353, 0.020823025601, 9)], ['insert', 'path', 'sys', 'dirname', 'path', 'os', '__file__', 'KP', 'KD', 'KI_PID'], ['out_dir', 'args', 'dpi', 'print', 'dumps', 'json', 'out', 'indent', '__name__', 'main'], (4.644527604771, 4.879991615152, 5.54517744448, 4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(0.020097826646, 1.003008413887, -0.491017507132, 0.931723984994, 0.321008124136), (0.359800586731, 1.053858016618, -0.151314747047, 0.978959674981, 5.746835886469), (1.319460883971, 1.197508144336, 0.808345550193, 1.112400499195, 21.074799315058), (-0.68696923549, 0.897168593199, -1.198084569268, 0.833406265884, -10.972465307198), (0.293366919456, 1.043913659416, -0.217748414322, 0.969722069401, 4.685738719751), (-0.194147930854, 0.97093828395, -0.705263264632, 0.901933099045, -3.100985205304), (0.184701840492, 1.027647744783, -0.326413493286, 0.954612183391, 2.950109600651), (0.094970887194, 1.014216051361, -0.416144446584, 0.942135088735, 1.516901647258), (0.0, 1.0, -0.511115333778, 0.928929380945, 0.0), (0.167156380737, 1.025021390914, -0.343958953041, 0.952172486117, 2.669868596382), (-0.528159700629, 0.920940557123, -1.039275034407, 0.855488741616, -8.435914874227), (0.369726898004, 1.055343871442, -0.141388435774, 0.980339929183, 5.905381714205), (-0.201175666464, 0.969886312621, -0.712291000242, 0.90095589197, -3.213234169575), (0.047923549253, 1.007173605067, -0.463191784525, 0.935593153459, 0.765448370049), (-0.054750609422, 0.991804462414, -0.5658659432, 0.921316305288, -0.874492089886), (-0.187221477956, 0.971975094419, -0.698336811734, 0.902896222753, -2.990353956927), (0.234595678216, 1.035116279411, -0.276519655562, 0.961549924639, 3.747027970772), (0.223602416104, 1.033470714297, -0.287512917674, 0.960021310857, 3.57144050498), (0.202547144894, 1.030318981953, -0.308568188884, 0.957093574081, 3.235139807732), (0.309166334236, 1.0462786504, -0.201948999542, 0.971918979012, 4.938091403963), (0.258236513792, 1.038655041054, -0.252878819986, 0.964837184302, 4.124626027272), (0.325021341142, 1.048651962888, -0.186093992636, 0.974123618712, 5.191332021197), (-6.61793064872, 0.009371768688, -7.129045982498, 0.008705711286, -105.703444487869), (0.32299278514, 1.048348311346, -0.188122548638, 0.973841547873, 5.158931355778), (-6.660801648883, 0.002954472207, -7.171916982661, 0.002744496038, -106.388192126743), (-5.257581542286, 0.21300041045, -5.768696876064, 0.197862339421, -83.975567015498), (-0.488853417947, 0.926824256328, -0.999968751725, 0.860954282675, -7.808103902784), (-6.625404273702, 0.00825305284, -7.13651960748, 0.007666503266, -105.822815322258)], [(86.674731810364, 1.844986645807, 86.372377268384, 1.839564280113), (84.606549992182, 1.824824068076, 84.304195450202, 1.81946095965), (105.071742243639, 2.024337972477, 104.769387701659, 2.018388498099), (161.065836104842, 2.570220960155, 160.763481562862, 2.562667150487), (116.089876458517, 2.131753087342, 115.787521916537, 2.125487922856), (74.424731810364, 1.725562146938, 74.122377268384, 1.720490766605), (74.424731810364, 1.725562146938, 74.122377268384, 1.720490766605), (96.314328413336, 1.938962482021, 96.011973871356, 1.933263923894), (116.297198720966, 2.133774259366, 115.994844178986, 2.12750315471), (69.24632439307, 1.675078170549, 68.94396985109, 1.670155161254), (62.66816856454, 1.610948132728, 62.365814022561, 1.606213599873), (-78.854168893791, 0.231255542535, -79.156523435771, 0.23057588877), (-95.80186572915, 0.066033485264, -96.10422027113, 0.065839414643), (-102.263166278808, 0.003042662392, -102.565520820788, 0.003033720089)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 0.146745066217, 8.879583249613), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 0.160269471174, 7.879583249613), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 0.159962944588, 7.294620748892), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 0.104947222561, 6.879583249613), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 0.041681769934, 6.557655154725), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 0.096023689329, 6.294620748892), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 0.040526114758, 6.072228327555), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 0.059794894494, 5.879583249613), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 0.065325117072, 5.70965824817), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 0.124723709873, 4.879257629481)], [('DT', 6, 0.012738853503, 0.006369426752, 0.019108280255, 6.294620748892, 0.055580874201, 0.012002961166, 3140.113312497518, -6.420611152181, 0.99795946546, 6.68109215425, 0.000553038221, 6.685347473399, 3380.642541252845, -6.626704606389, 240.529228755327, -0.206093454208, 3100.165399374263, -46.368524275436, 0.985263618508, 6.667022364246, -0.013516751783, 6.671323439515, 3338.693028373113, -48.576217486121, 238.52762899885, -2.207693210685), ('INTEGRAL_CLAMP', 3, 0.006369426752, 0.027600849257, 0.033970276008, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130138, 240.536972259304, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605898, 239.142946904061, -1.592375305474), ('KD', 3, 0.006369426752, 0.033970276008, 0.04033970276, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130138, 240.536972259304, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253337, -27.790509605896, 239.142946904062, -1.592375305472), ('KI_PID', 3, 0.006369426752, 0.04033970276, 0.046709129512, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253337, -27.790509605897, 239.142946904062, -1.592375305473), ('KP', 3, 0.006369426752, 0.046709129512, 0.053078556263, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253337, -27.790509605896, 239.142946904062, -1.592375305472), ('Q_START', 4, 0.008492569002, 0.053078556263, 0.061571125265, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556265, -7.278781302969, 240.5321740908, -0.203148118734, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578342, -35.059970280891, 238.939891051852, -1.795431157683), ('Q_STEP', 5, 0.010615711253, 0.061571125265, 0.072186836518, 6.557655154725, 0.04825286817, 0.010420442483, 3139.822818442065, -6.711105207634, 0.997867143539, 6.680474081792, -6.5034237e-05, 6.684729400941, 3380.35303463565, -6.916211223584, 240.530216193585, -0.205106015949, 3106.57059696541, -39.963326684289, 0.987299254464, 6.666460508509, -0.01407860752, 6.670752354003, 3345.305059117033, -41.964186742201, 238.734462151623, -2.000860057911), ('T_END', 3, 0.006369426752, 0.076433121019, 0.082802547771, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130138, 240.536972259304, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605897, 239.142946904061, -1.592375305473), ('_', 15, 0.031847133758, 0.084925690021, 0.116772823779, 4.972692654004, 0.109770952004, 0.023705573059, 3141.513567992949, -5.02035565675, 0.998404480683, 6.684071421262, 0.003532305233, 6.688326740411, 3382.041090629335, -5.228155229898, 240.527522636386, -0.207799573148, 3050.651418475328, -95.882505174371, 0.969527579393, 6.690025040516, 0.009485924487, 6.694411005428, 3287.286579955413, -99.98266590382, 236.635161480085, -4.100160729449), ('abs', 3, 0.006369426752, 0.12101910828, 0.127388535032, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130138, 240.536972259304, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605897, 239.142946904061, -1.592375305473), ('ap', 4, 0.008492569002, 0.135881104034, 0.144373673036, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556266, -7.278781302968, 240.532174090801, -0.203148118733, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578342, -35.059970280891, 238.939891051852, -1.795431157682), ('args', 6, 0.012738853503, 0.148619957537, 0.16135881104, 6.294620748892, 0.055580874201, 0.012002961166, 3140.113312497518, -6.420611152181, 0.99795946546, 6.68109215425, 0.000553038221, 6.685347473399, 3380.642541252845, -6.626704606388, 240.529228755327, -0.206093454207, 3100.165399374263, -46.368524275436, 0.985263618508, 6.667022364246, -0.013516751783, 6.671323439515, 3338.693028373114, -48.57621748612, 238.527628998851, -2.207693210684), ('ax', 3, 0.006369426752, 0.16135881104, 0.167728237792, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729093, -7.76420813014, 240.536972259302, -0.198349950233, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605897, 239.142946904061, -1.592375305473), ('axes', 9, 0.019108280255, 0.167728237792, 0.186836518047, 5.70965824817, 0.075623570382, 0.016331279268, 3140.742502980609, -5.79142066909, 0.998159428498, 6.682430857406, 0.001891741376, 6.686686176554, 3381.270572475456, -5.998673383778, 240.528069494847, -0.207252714687, 3082.287595229277, -64.246328420422, 0.979581873268, 6.671618171492, -0.008920944537, 6.675947175821, 3320.189558978383, -67.07968688085, 237.901963749106, -2.833358460428), ('bench', 4, 0.008492569002, 0.193205944798, 0.2016985138, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556264, -7.278781302969, 240.5321740908, -0.203148118735, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578342, -35.059970280891, 238.939891051852, -1.795431157682), ('c', 3, 0.006369426752, 0.2016985138, 0.208067940552, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729092, -7.764208130141, 240.5369722593, -0.198349950234, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253338, -27.790509605896, 239.142946904063, -1.592375305472), ('col', 9, 0.019108280255, 0.210191082803, 0.229299363057, 5.70965824817, 0.075623570382, 0.016331279268, 3140.742502980609, -5.79142066909, 0.998159428498, 6.682430857406, 0.001891741376, 6.686686176554, 3381.270572475456, -5.998673383778, 240.528069494847, -0.207252714687, 3082.287595229277, -64.246328420422, 0.979581873268, 6.671618171492, -0.008920944537, 6.675947175821, 3320.189558978383, -67.07968688085, 237.901963749106, -2.833358460428), ('ctl', 5, 0.010615711253, 0.237791932059, 0.248407643312, 6.557655154725, 0.04825286817, 0.010420442483, 3139.822818442065, -6.711105207634, 0.997867143539, 6.680474081792, -6.5034237e-05, 6.684729400941, 3380.353034635649, -6.916211223584, 240.530216193585, -0.20510601595, 3106.57059696541, -39.963326684289, 0.987299254464, 6.666460508509, -0.01407860752, 6.670752354003, 3345.305059117034, -41.964186742199, 238.734462151624, -2.00086005791), ('default', 3, 0.006369426752, 0.248407643312, 0.254777070064, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253337, -27.790509605896, 239.142946904062, -1.592375305472), ('e', 7, 0.014861995754, 0.263269639066, 0.27813163482, 6.072228327555, 0.062553366486, 0.013508704919, 3140.354887417704, -6.179036231995, 0.99803624039, 6.681606143442, 0.001067027413, 6.685861462591, 3380.883549352348, -6.385696506885, 240.528661934644, -0.20666027489, 3094.004879275675, -52.529044374024, 0.983305743511, 6.668113963956, -0.012425152073, 6.672424308784, 3332.32468981327, -54.944556045963, 238.319810537595, -2.415511671939), ('err', 3, 0.006369426752, 0.282377919321, 0.288747346072, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253335, -27.790509605898, 239.14294690406, -1.592375305474), ('f', 6, 0.012738853503, 0.290870488323, 0.303609341826, 6.294620748892, 0.055580874201, 0.012002961166, 3140.113312497518, -6.420611152181, 0.99795946546, 6.68109215425, 0.000553038221, 6.685347473399, 3380.642541252845, -6.626704606388, 240.529228755327, -0.206093454207, 3100.165399374263, -46.368524275436, 0.985263618508, 6.667022364246, -0.013516751783, 6.671323439515, 3338.693028373114, -48.576217486119, 238.527628998851, -2.207693210683), ('fig', 4, 0.008492569002, 0.307855626327, 0.316348195329, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556262, -7.278781302971, 240.532174090798, -0.203148118736, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578344, -35.05997028089, 238.939891051853, -1.795431157681), ('float', 7, 0.014861995754, 0.31847133758, 0.333333333333, 6.072228327555, 0.062553366486, 0.013508704919, 3140.354887417704, -6.179036231995, 0.99803624039, 6.681606143442, 0.001067027413, 6.685861462591, 3380.883549352349, -6.385696506884, 240.528661934645, -0.206660274889, 3094.004879275675, -52.529044374024, 0.983305743511, 6.668113963956, -0.012425152073, 6.672424308784, 3332.324689813269, -54.944556045964, 238.319810537595, -2.41551167194), ('gazebo', 3, 0.006369426752, 0.333333333333, 0.339702760085, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253337, -27.790509605896, 239.142946904062, -1.592375305472), ('inertia', 4, 0.008492569002, 0.367303609342, 0.375796178344, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556265, -7.278781302968, 240.532174090801, -0.203148118734, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578341, -35.059970280892, 238.939891051851, -1.795431157683), ('join', 3, 0.006369426752, 0.392781316348, 0.3991507431, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729094, -7.764208130139, 240.536972259303, -0.198349950232, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253338, -27.790509605895, 239.142946904063, -1.592375305471), ('k', 4, 0.008492569002, 0.403397027601, 0.411889596603, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556265, -7.278781302969, 240.5321740908, -0.203148118734, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578343, -35.05997028089, 238.939891051853, -1.795431157682), ('key', 3, 0.006369426752, 0.411889596603, 0.418259023355, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253338, -27.790509605896, 239.142946904063, -1.592375305472), ('ki', 8, 0.016985138004, 0.418259023355, 0.435244161359, 5.879583249613, 0.069221512566, 0.014948723624, 3140.561693513224, -5.972230136475, 0.998101965438, 6.682046156411, 0.001507040382, 6.68630147556, 3381.090000229816, -6.179245629417, 240.528306716592, -0.207015492942, 3088.054274531567, -58.479649118131, 0.981414581715, 6.669663659895, -0.010875456134, 6.673983314323, 3326.165491218419, -61.103754640815, 238.111216686851, -2.624105522683), ('label', 4, 0.008492569002, 0.43949044586, 0.447983014862, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556264, -7.278781302969, 240.5321740908, -0.203148118735, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578343, -35.05997028089, 238.939891051853, -1.795431157682), ('len', 8, 0.016985138004, 0.450106157113, 0.467091295117, 5.879583249613, 0.069221512566, 0.014948723624, 3140.561693513224, -5.972230136475, 0.998101965438, 6.682046156411, 0.001507040382, 6.68630147556, 3381.090000229815, -6.179245629418, 240.528306716591, -0.207015492943, 3088.054274531567, -58.479649118131, 0.981414581715, 6.669663659895, -0.010875456134, 6.673983314323, 3326.165491218419, -61.103754640814, 238.111216686852, -2.624105522682), ('math', 6, 0.012738853503, 0.486199575372, 0.498938428875, 6.294620748892, 0.055580874201, 0.012002961166, 3140.113312497518, -6.420611152181, 0.99795946546, 6.68109215425, 0.000553038221, 6.685347473399, 3380.642541252845, -6.626704606389, 240.529228755327, -0.206093454208, 3100.165399374263, -46.368524275436, 0.985263618508, 6.667022364246, -0.013516751783, 6.671323439515, 3338.693028373114, -48.57621748612, 238.527628998851, -2.207693210684), ('max', 8, 0.016985138004, 0.501061571125, 0.51804670913, 5.879583249613, 0.069221512566, 0.014948723624, 3140.561693513224, -5.972230136475, 0.998101965438, 6.682046156411, 0.001507040382, 6.68630147556, 3381.090000229816, -6.179245629417, 240.528306716591, -0.207015492943, 3088.054274531567, -58.479649118131, 0.981414581715, 6.669663659895, -0.010875456134, 6.673983314323, 3326.165491218419, -61.103754640814, 238.111216686852, -2.624105522682), ('name', 6, 0.012738853503, 0.52016985138, 0.532908704883, 6.294620748892, 0.055580874201, 0.012002961166, 3140.113312497518, -6.420611152181, 0.99795946546, 6.68109215425, 0.000553038221, 6.685347473399, 3380.642541252844, -6.626704606389, 240.529228755326, -0.206093454208, 3100.165399374263, -46.368524275436, 0.985263618508, 6.667022364246, -0.013516751783, 6.671323439515, 3338.693028373115, -48.576217486118, 238.527628998852, -2.207693210682), ('open', 3, 0.006369426752, 0.535031847134, 0.541401273885, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130138, 240.536972259304, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253338, -27.790509605895, 239.142946904064, -1.592375305471), ('os', 5, 0.010615711253, 0.541401273885, 0.552016985138, 6.557655154725, 0.04825286817, 0.010420442483, 3139.822818442065, -6.711105207634, 0.997867143539, 6.680474081792, -6.5034237e-05, 6.684729400941, 3380.353034635649, -6.916211223584, 240.530216193585, -0.20510601595, 3106.57059696541, -39.963326684289, 0.987299254464, 6.666460508509, -0.01407860752, 6.670752354003, 3345.305059117033, -41.9641867422, 238.734462151624, -2.000860057911), ('out', 3, 0.006369426752, 0.552016985138, 0.55838641189, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253338, -27.790509605895, 239.142946904063, -1.592375305471), ('out_dir', 4, 0.008492569002, 0.55838641189, 0.566878980892, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556264, -7.278781302969, 240.5321740908, -0.203148118735, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578345, -35.059970280888, 238.939891051855, -1.79543115768), ('p', 12, 0.025477707006, 0.566878980892, 0.592356687898, 5.294620748892, 0.093501947624, 0.020192202127, 3141.178980171272, -5.354943478427, 0.998298145322, 6.683359532279, 0.00282041625, 6.687614851428, 3381.706671590264, -5.562574268969, 240.527691418993, -0.207630790542, 3065.90857071767, -80.625352932029, 0.974376455208, 6.679539369755, -0.000999746274, 6.68389666823, 3303.179395780715, -84.089850078518, 237.270825063045, -3.464497146489), ('path', 9, 0.019108280255, 0.59872611465, 0.617834394904, 5.70965824817, 0.075623570382, 0.016331279268, 3140.742502980609, -5.79142066909, 0.998159428498, 6.682430857406, 0.001891741376, 6.686686176554, 3381.270572475458, -5.998673383775, 240.52806949485, -0.207252714685, 3082.287595229277, -64.246328420422, 0.979581873268, 6.671618171492, -0.008920944537, 6.675947175821, 3320.189558978381, -67.079686880852, 237.901963749104, -2.833358460431), ('payload', 6, 0.012738853503, 0.617834394904, 0.630573248408, 6.294620748892, 0.055580874201, 0.012002961166, 3140.113312497518, -6.420611152181, 0.99795946546, 6.68109215425, 0.000553038221, 6.685347473399, 3380.642541252844, -6.626704606389, 240.529228755326, -0.206093454208, 3100.165399374263, -46.368524275436, 0.985263618508, 6.667022364246, -0.013516751783, 6.671323439515, 3338.693028373114, -48.57621748612, 238.527628998851, -2.207693210684), ('payload_kg', 5, 0.010615711253, 0.630573248408, 0.64118895966, 6.557655154725, 0.04825286817, 0.010420442483, 3139.822818442065, -6.711105207634, 0.997867143539, 6.680474081792, -6.5034237e-05, 6.684729400941, 3380.35303463565, -6.916211223584, 240.530216193585, -0.205106015949, 3106.57059696541, -39.963326684289, 0.987299254464, 6.666460508509, -0.01407860752, 6.670752354003, 3345.305059117034, -41.964186742199, 238.734462151624, -2.00086005791), ('plant_coeffs', 3, 0.006369426752, 0.645435244161, 0.651804670913, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605898, 239.142946904061, -1.592375305474), ('q', 6, 0.012738853503, 0.660297239915, 0.673036093418, 6.294620748892, 0.055580874201, 0.012002961166, 3140.113312497518, -6.420611152181, 0.99795946546, 6.68109215425, 0.000553038221, 6.685347473399, 3380.642541252845, -6.626704606389, 240.529228755327, -0.206093454208, 3100.165399374263, -46.368524275436, 0.985263618508, 6.667022364246, -0.013516751783, 6.671323439515, 3338.693028373113, -48.576217486121, 238.52762899885, -2.207693210685), ('qd', 6, 0.012738853503, 0.673036093418, 0.685774946921, 6.294620748892, 0.055580874201, 0.012002961166, 3140.113312497518, -6.420611152181, 0.99795946546, 6.68109215425, 0.000553038221, 6.685347473399, 3380.642541252845, -6.626704606389, 240.529228755327, -0.206093454208, 3100.165399374263, -46.368524275436, 0.985263618508, 6.667022364246, -0.013516751783, 6.671323439515, 3338.693028373112, -48.576217486122, 238.527628998849, -2.207693210686), ('qdes', 3, 0.006369426752, 0.690021231423, 0.696390658174, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605898, 239.142946904061, -1.592375305474), ('qq', 4, 0.008492569002, 0.696390658174, 0.704883227176, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556265, -7.278781302968, 240.532174090801, -0.203148118734, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578342, -35.059970280891, 238.939891051852, -1.795431157683), ('r', 18, 0.03821656051, 0.704883227176, 0.743099787686, 4.70965824817, 0.124757439597, 0.026941978229, 3141.784959692334, -4.748963957365, 0.998490731684, 6.684648850409, 0.00410973438, 6.688904169558, 3382.312392651153, -4.956853208081, 240.527432958819, -0.207889250716, 3036.294222848984, -110.239700800715, 0.964964718806, 6.70263625353, 0.022097137501, 6.707051264567, 3272.289481141812, -114.979764717421, 235.995258292828, -4.740063916706), ('rows', 18, 0.03821656051, 0.749469214437, 0.787685774947, 4.70965824817, 0.124757439597, 0.026941978229, 3141.784959692334, -4.748963957365, 0.998490731684, 6.684648850409, 0.00410973438, 6.688904169558, 3382.312392651153, -4.956853208081, 240.527432958819, -0.207889250716, 3036.294222848984, -110.239700800715, 0.964964718806, 6.70263625353, 0.022097137501, 6.707051264567, 3272.289481141813, -114.97976471742, 235.995258292829, -4.740063916705), ('run_step', 3, 0.006369426752, 0.787685774947, 0.794055201699, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253337, -27.790509605897, 239.142946904062, -1.592375305473), ('series', 3, 0.006369426752, 0.802547770701, 0.808917197452, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729094, -7.764208130139, 240.536972259303, -0.198349950232, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253338, -27.790509605896, 239.142946904063, -1.592375305472), ('sqrt', 3, 0.006369426752, 0.823779193206, 0.830148619958, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605897, 239.142946904061, -1.592375305473), ('ss', 3, 0.006369426752, 0.830148619958, 0.836518046709, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605897, 239.142946904061, -1.592375305473), ('stats', 4, 0.008492569002, 0.836518046709, 0.845010615711, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556265, -7.278781302968, 240.532174090801, -0.203148118734, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578343, -35.05997028089, 238.939891051853, -1.795431157681), ('sum', 7, 0.014861995754, 0.849256900212, 0.864118895966, 6.072228327555, 0.062553366486, 0.013508704919, 3140.354887417704, -6.179036231995, 0.99803624039, 6.681606143442, 0.001067027413, 6.685861462591, 3380.883549352348, -6.385696506885, 240.528661934644, -0.20666027489, 3094.004879275675, -52.529044374024, 0.983305743511, 6.668113963956, -0.012425152073, 6.672424308784, 3332.324689813269, -54.944556045964, 238.319810537595, -2.41551167194), ('t', 9, 0.019108280255, 0.872611464968, 0.891719745223, 5.70965824817, 0.075623570382, 0.016331279268, 3140.742502980609, -5.79142066909, 0.998159428498, 6.682430857406, 0.001891741376, 6.686686176554, 3381.270572475457, -5.998673383776, 240.528069494849, -0.207252714686, 3082.287595229277, -64.246328420422, 0.979581873268, 6.671618171492, -0.008920944537, 6.675947175821, 3320.18955897838, -67.079686880853, 237.901963749103, -2.833358460431), ('tau', 8, 0.016985138004, 0.893842887473, 0.910828025478, 5.879583249613, 0.069221512566, 0.014948723624, 3140.561693513224, -5.972230136475, 0.998101965438, 6.682046156411, 0.001507040382, 6.68630147556, 3381.090000229816, -6.179245629417, 240.528306716591, -0.207015492943, 3088.054274531567, -58.479649118131, 0.981414581715, 6.669663659895, -0.010875456134, 6.673983314323, 3326.165491218419, -61.103754640814, 238.111216686852, -2.624105522682), ('taus', 4, 0.008492569002, 0.910828025478, 0.91932059448, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556266, -7.278781302968, 240.532174090801, -0.203148118733, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578343, -35.05997028089, 238.939891051853, -1.795431157682), ('tip', 3, 0.006369426752, 0.92144373673, 0.927813163482, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729095, -7.764208130139, 240.536972259303, -0.198349950231, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253336, -27.790509605898, 239.142946904061, -1.592375305474), ('track', 4, 0.008492569002, 0.927813163482, 0.936305732484, 6.879583249613, 0.040497356543, 0.00874560188, 3139.458290465464, -7.075633184234, 0.997751292897, 6.679698490352, -0.000840625677, 6.683953809501, 3379.990464556266, -7.278781302968, 240.532174090801, -0.203148118733, 3113.26938452649, -33.264539123209, 0.989428196253, 6.66652973132, -0.014009384709, 6.670812386566, 3352.209275578342, -35.059970280891, 238.939891051852, -1.795431157682), ('w', 3, 0.006369426752, 0.949044585987, 0.955414012739, 7.294620748892, 0.032205387295, 0.006954910634, 3138.968065469791, -7.565858179908, 0.997595494483, 6.678655458446, -0.001883657583, 6.682910777595, 3379.505037729092, -7.764208130141, 240.536972259301, -0.198349950233, 3120.335789349275, -26.198134300424, 0.991673970491, 6.667384165276, -0.013154950753, 6.67165766955, 3359.478736253338, -27.790509605895, 239.142946904063, -1.592375305471), ('x', 18, 0.03821656051, 0.96178343949, 1.0, 4.70965824817, 0.124757439597, 0.026941978229, 3141.784959692334, -4.748963957365, 0.998490731684, 6.684648850409, 0.00410973438, 6.688904169558, 3382.312392651153, -4.95685320808, 240.52743295882, -0.207889250715, 3036.294222848984, -110.239700800715, 0.964964718806, 6.70263625353, 0.022097137501, 6.707051264567, 3272.289481141812, -114.979764717421, 235.995258292828, -4.740063916706)], (63, (3097.182732738213, 3106.588845410461, 3029.613683732955, 3113.655250233246), (3133.070121846016, 3132.777751349435, 3132.287526353762, 3135.104420576305)), ((0, 0, 0, 0, 0, 63), ([], [], [], [], [], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', '_', 'abs', 'ap', 'args', 'ax', 'axes', 'bench', 'c', 'col', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'ki', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'r', 'rows', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 't', 'tau', 'taus', 'tip', 'track', 'w', 'x']), [('r', 18, 3029.613683732955, 3135.104420576305), ('rows', 18, 3029.613683732955, 3135.104420576305), ('x', 18, 3029.613683732955, 3135.104420576305), ('_', 15, 3043.970879359299, 3134.83302887692), ('p', 12, 3059.22803160164, 3134.498441055242), ('axes', 9, 3075.607056113248, 3134.061963864579), ('col', 9, 3075.607056113248, 3134.061963864579), ('path', 9, 3075.607056113248, 3134.061963864579), ('t', 9, 3075.607056113248, 3134.061963864579), ('ki', 8, 3081.373735415538, 3133.881154397195)], [('INTEGRAL_CLAMP', 3, 3113.655250233246, 3132.287526353762), ('KD', 3, 3113.655250233246, 3132.287526353762), ('KI_PID', 3, 3113.655250233246, 3132.287526353762), ('KP', 3, 3113.655250233246, 3132.287526353762), ('T_END', 3, 3113.655250233246, 3132.287526353762), ('abs', 3, 3113.655250233246, 3132.287526353762), ('ax', 3, 3113.655250233246, 3132.287526353762), ('c', 3, 3113.655250233246, 3132.287526353762), ('default', 3, 3113.655250233246, 3132.287526353762), ('err', 3, 3113.655250233246, 3132.287526353762)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-arithmetic-coding inventory")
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
