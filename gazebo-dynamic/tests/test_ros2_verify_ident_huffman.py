import ast,collections,math,os,unittest
# Distinct case-sensitively; Huffman optimal prefix-code length/redundancy profile.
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
 base=L_of(dict(freq),lengths)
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
 ls=list(lengths.values()); Hbits=H/math.log(2)
 lmax=max(ls); lmin=min(ls)
 tvar=sum(ps[v]*(lengths[v]-base)**2 for v in freq)
 kraft=sum(2.0**-l for l in ls)
 sh={v:(0 if ps[v]>=1 else math.ceil(-math.log2(ps[v]))) for v in freq}
 Ls=sum(ps[v]*sh[v] for v in freq)
 cls=[(sum(1 for v in freq if lengths[v]<sh[v]),
  sum(ps[v] for v in freq if lengths[v]<sh[v])),
  (sum(1 for v in freq if lengths[v]==sh[v]),
  sum(ps[v] for v in freq if lengths[v]==sh[v])),
  (sum(1 for v in freq if lengths[v]>sh[v]),
  sum(ps[v] for v in freq if lengths[v]>sh[v]))]
 fixed=math.ceil(math.log2(V)) if V>1 else 0
 fam=tuple(r12(v) for v in (H,Hbits,H/math.log(10),eff,ev,1-ev,lnV-H,
  base,sum(freq[v]*lengths[v] for v in freq),base-Hbits,
  (base-Hbits)/base if base else 0.0,Hbits/base if base else 0.0,
  base/Hbits if Hbits else 0.0,kraft,1-kraft,lmax,lmin,
  sum(ls)/V,med7(sorted(ls)),
  math.sqrt(sum((l-sum(ls)/V)**2 for l in ls)/V),
  base,tvar,math.sqrt(tvar),sum(freq[v]*lengths[v] for v in freq),
  V-1 if V>=1 else 0,
  Ls,Ls-Hbits,sum(2.0**-sh[v] for v in freq),
  cls[0][0],cls[0][0]/V,cls[0][1],cls[1][0],cls[1][0]/V,cls[1][1],
  cls[2][0],cls[2][0]/V,cls[2][1],
  sum(sh[v]-lengths[v] for v in freq)/V,
  sum(ps[v]*(sh[v]-lengths[v]) for v in freq),
  fixed,fixed,fixed-base,fixed/base if base else 0.0,
  N*fixed-sum(freq[v]*lengths[v] for v in freq),
  8*N-sum(freq[v]*lengths[v] for v in freq)))
 max_ids=sorted(v for v in freq if lengths[v]==lmax)
 min_ids=sorted(v for v in freq if lengths[v]==lmin)
 dist=[]; ct=0.0; ck=0.0; ce=0.0
 for l in sorted(set(ls)):
  ids_l=[v for v in freq if lengths[v]==l]
  ts=len(ids_l)/V; tk=sum(ps[v] for v in ids_l)
  te=sum(-ps[v]*math.log2(ps[v]) for v in ids_l)/Hbits if Hbits else 0.0
  ct+=ts; ck+=tk; ce+=te
  dist.append(tuple(r12(v) for v in (l,len(ids_l),ts,tk,te,ct,ck,ce)))
 top10=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))[:10]
 bot10=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))[:10]
 cw_top=[(v,f,lengths[v],can[v],codes[v]) for v,f in top10]
 cw_bot=[(v,f,lengths[v],can[v],codes[v]) for v,f in bot10]
 def variant(weights,extra=None):
  lengths2,_,_=huff(weights)
  L2=L_of(weights,lengths2); Hb2=Hbits_of(weights)
  row=[L2,L2-Hb2,max(lengths2.values()) if lengths2 else 0,
   sum(2.0**-l for l in lengths2.values()),L2-base,
   L2/base if base else 0.0]
  if extra is not None: row.append(lengths2.get(extra,0))
  return tuple(r12(v) for v in row)
 qkn={v:0.0 for v in freq}
 _Hkn,_Hm,_lam,_info,_ql,_qm=kn(fs)
 for i,v in enumerate(freq): qkn[v]=_ql[i]
 _sg=sgt(fs); qsg={v:_sg[4][i] for i,v in enumerate(freq)}
 wb_w={v:f/(N+V1) for v,f in freq.items()}; wb_w["\x00unseen"]=V1/(N+V1) if N+V1 else 0.0
 hap_m={v:f for v,f in freq.items() if f>1}
 if V1: hap_m["\x00hapax"]=V1
 fulls=[variant({v:f+1 for v,f in freq.items()}),
  variant({v:f+0.5 for v,f in freq.items()}),
  variant({v:f+1/V for v,f in freq.items()}),
  variant({v:f+1/math.sqrt(N) for v,f in freq.items()}),
  variant({v:0.9*ps[v]+0.1/V for v in freq}),
  variant(qkn),
  variant(wb_w,extra="\x00unseen"),
  variant(qsg),
  variant(hap_m),
  variant({v:f for v,f in freq.items() if f>=2}),
  variant({v:min(f,2) for v,f in freq.items()}),
  variant({v:min(f,5) for v,f in freq.items()}),
  variant({v:min(f,10) for v,f in freq.items()}),
  variant({v:max(f,2) for v,f in freq.items()})]
 # Shannon-Fano
 sf_items=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 sf_len={}
 def sf(group,depth):
  if len(group)==1: sf_len[group[0][0]]=depth; return
  tot=sum(f for _,f in group); best=None; acc=0
  for j in range(len(group)-1):
   acc+=group[j][1]
   diff=abs(tot-2*acc)
   if best is None or diff<best[0]: best=(diff,j)
  j=best[1]
  sf(group[:j+1],depth+1); sf(group[j+1:],depth+1)
 if sf_items: sf(sf_items,0)
 Lsf=sum(ps[v]*sf_len[v] for v in freq)
 dd=[tuple(r12(v) for v in (Lsf,Lsf-Hbits,max(sf_len.values()),
  min(sf_len.values()),sum(2.0**-l for l in sf_len.values()),
  Lsf-base,Lsf/base if base else 0.0))]
 grids=[tuple(r12(v) for v in (base,base)),
  tuple(r12(v) for v in (V1,base/math.log(V1) if V1>1 else 0.0,bev)),
  tuple(r12(v) for v in (V-V1,base/math.log(V-V1) if V-V1>1 else 0.0,bev))]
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
 ent_comps=[Hsgt_c,Hfull_sgt,Hsb_c,Hkatz_c,Hjm_c,Hkn_c,Hmkn,Hwb_c,Hfull_c,post_ent(fs,1/V) if V else 0.0,post_ent(fs,1.0),post_ent(fs,0.5),
  post_ent(fs,1/math.sqrt(N)) if N else 0.0,nsb(fs),H+B1,H+B1+B2,Hg,Hhs,Hcs,sdb,jack,S2,1-S2,
  -math.log(S2) if S2>0 else 0.0,max(fs)/N if N else 0.0]
 rich_comps=[Sc,Sbc,Sz,Scb,Scl,Set,Set,Sj1,Sj2,Sboot,V/C if C>0 else float(V),
  (V-1)/math.log(N) if N>1 else 0.0,V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 ent_pairs=[tuple(r12(v) for v in (c/math.log(2)-base,
  (c/math.log(2))/base if base else 0.0,
  c/math.log(2)-Hbits,(c/math.log(2))/Hbits if Hbits else 0.0,
  (c-H)/sdb if sdb else 0.0)) for c in ent_comps]
 rich_pairs=[tuple(r12(v) for v in (c-eff,c/eff if eff else 0.0,
  c-2**base,c/(2**base) if base else 0.0)) for c in rich_comps]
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
  lk=[lengths[v] for v in ids_k]
  cb=sum(freq[v]*lengths[v] for v in ids_k)
  tot_cb=sum(freq[v]*lengths[v] for v in freq)
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(sh1),r12(cs1),
   r12(sum(lk)/len(lk)) if lk else 0.0,min(lk) if lk else 0,
   max(lk) if lk else 0,r12(cb/tot_cb) if tot_cb else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 g1=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 gmass=0.0; g2=0.0
 ids_g=[v for v,f in freq.items() if f>10]
 lk_g=[lengths[v] for v in ids_g]
 cb_g=sum(freq[v]*lengths[v] for v in ids_g)
 tot_cb=sum(freq[v]*lengths[v] for v in freq)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(g1),r12(cs1+g1),
  r12(sum(lk_g)/len(lk_g)) if lk_g else 0.0,min(lk_g) if lk_g else 0,
  max(lk_g) if lk_g else 0,r12(cb_g/tot_cb) if tot_cb else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=ps[v]; term=-p*math.log(p) if p>0 else 0.0
  def huff_stats(w):
   l2,_,_=huff(w); L2=L_of(w,l2); Hb2=Hbits_of(w)
   return L2,Hb2,L2-Hb2,(max(l2.values()) if l2 else 0)
  Ho,Hbo,Ro,mxo=huff_stats({u:(freq[u]-1 if u==v else freq[u]) for u in freq if (freq[u]-1 if u==v else freq[u])>0})
  Ht,Hbt,Rt,mxt=huff_stats({u:freq[u] for u in freq if u!=v})
  detail.append((v,f,r12(p),lengths[v],can[v],r12(term),r12(term/H) if H else 0.0,
   r12(Ho),r12(Ho-base),r12(Ho/base) if base else 0.0,
   r12(Hbo),r12(Hbo-Hbits),r12(Ro),r12(Ro-(base-Hbits)),mxo,
   r12(Ht),r12(Ht-base),r12(Ht/base) if base else 0.0,
   r12(Hbt),r12(Hbt-Hbits),r12(Rt),r12(Rt-(base-Hbits)),mxt))
  E.append((v,f,Ht-base,Ho-base))
 agg=(len(E),summ([e[2] for e in E]),summ([e[3] for e in E]))
 db=[sorted(e[0] for e in E if e[2]<-0.01),
  sorted(e[0] for e in E if -0.01<=e[2]<-0.001),
  sorted(e[0] for e in E if -0.001<=e[2]<0),
  sorted(e[0] for e in E if 0<=e[2]<0.001),
  sorted(e[0] for e in E if 0.001<=e[2]<0.01),
  sorted(e[0] for e in E if e[2]>=0.01)]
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
  fam,max_ids,min_ids,merges,dist,cw_top,cw_bot,fulls,dd,grids,sens,comp,ent_pairs,rich_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 66.897749439794, 0.912705753784, 0.087294246216, 0.402004860081, 6.112359550562, 2176, 0.048473778839, 0.007930452788, 0.992069547212, 1.007993847619, 1.0, 0.0, 8, 4, 7.0, 7.0, 0.92736184955, 6.112359550562, 1.240184320162, 1.113635631686, 2176, 99, 6.522471910112, 0.458586138389, 0.73828125, 66, 0.66, 0.410112359551, 34, 0.34, 0.589887640449, 0, 0.0, 0, 0.66, 0.410112359551, 7, 7, 0.887640449438, 1.145220588235, 316, 672), ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], ['errors'], [2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 5, 6, 6, 6, 6, 6, 6, 7, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 10, 10, 10, 10, 12, 12, 12, 13, 14, 16, 16, 16, 16, 16, 16, 16, 16, 18, 20, 20, 23, 24, 26, 27, 31, 32, 32, 32, 32, 34, 40, 46, 50, 58, 64, 64, 74, 96, 122, 138, 218, 356], [(4, 1, 0.01, 0.064606741573, 0.04210780525, 0.01, 0.064606741573, 0.04210780525), (5, 8, 0.08, 0.286516853933, 0.225407816063, 0.09, 0.351123595506, 0.267515621312), (6, 13, 0.13, 0.210674157303, 0.205489820374, 0.22, 0.561797752809, 0.473005441686), (7, 46, 0.46, 0.348314606742, 0.401355041366, 0.68, 0.910112359551, 0.874360483052), (8, 32, 0.32, 0.089887640449, 0.125639516948, 1.0, 1.0, 1.0)], [('errors', 23, 4, '0000', '1000'), ('append', 16, 5, '00011', '11011'), ('rel', 16, 5, '00101', '11100'), ('root', 15, 5, '00110', '11010'), ('str', 13, 5, '01000', '10110'), ('warnings', 13, 5, '01001', '10111'), ('REQUIRED', 11, 5, '00010', '10010'), ('ok', 9, 5, '00100', '01010'), ('sorted', 9, 5, '00111', '01011'), ('Path', 8, 6, '010101', '111010')], [('ArgumentParser', 1, 8, '11100000', '00110010'), ('JSONDecodeError', 1, 8, '11100001', '00110011'), ('OSError', 1, 8, '11100010', '00110100'), ('TemporaryDirectory', 1, 8, '11100011', '00110101'), ('__doc__', 1, 8, '11100100', '00110110'), ('__file__', 1, 8, '11100101', '00110111'), ('__name__', 1, 8, '11100110', '00111000'), ('action', 1, 8, '11100111', '00111001'), ('any', 1, 8, '11101000', '00111010'), ('argparse', 1, 8, '11101001', '00111011')], [(6.30701754386, 0.026351790986, 8, 1.0, 0.194657993298, 1.031846620227), (6.221674876847, 0.02931610013, 8, 1.0, 0.109315326285, 1.017884308896), (6.114845938375, 0.04783049724, 8, 1.0, 0.002486387814, 1.000406780359), (6.125380544503, 0.045217437686, 8, 1.0, 0.013020993942, 1.002130272906), (6.201123595506, 0.031548657834, 8, 1.0, 0.088764044944, 1.014522058824), (6.112359550562, 0.048473778839, 8, 1.0, 0.0, 1.0), (6.020618556701, 0.046009236912, 8, 1.0, -0.091740993861, 0.984990903578, 4), (5.953130544588, 0.033299014187, 9, 1.0, -0.159229005974, 0.973949666302), (5.662921348315, 0.048473778839, 7, 1.0, -0.449438202247, 0.926470588235), (5.728395061728, 0.038599894308, 7, 1.0, -0.383964488833, 0.93718228032), (6.666666666667, 0.083873053412, 7, 1.0, 0.554307116105, 1.09068627451), (6.42641509434, 0.023249092034, 8, 1.0, 0.314055543778, 1.051380410655), (6.263322884013, 0.034444028657, 8, 1.0, 0.150963333451, 1.024698045362), (6.268041237113, 0.046009236912, 8, 1.0, 0.155681686552, 1.025469981807)], 0.5979897507806657, [(6.112359550562, 6.112359550562), (32, 1.763654162345, 1.327282012109), (68, 1.448595423363, 1.327282012109)], [(6.12324929972, 0.010889749158, 1.001781594991, 6.074688480582, 0.010802708859, 8.7040299e-05, 8), (6.101408450704, -0.010951099858, 0.998208367854, 6.053033618081, -0.010852153643, -9.8946215e-05, 8)], (3.82019822168, 4.34828188288, 4.064424815987, 4.331693798855, 4.2764234733, 4.203165325908, 4.294953342162, 3.935488187489, 4.427117493849, 4.078455685696, 4.250559914735, 4.178169730707, 4.088757453753, 4.337893617063, 4.342210269728, 4.329694267615, 4.401834738896, 4.364638100325, 4.411766177961, 0.05176883541, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(-0.600978520932, 0.901678146392, -0.552504742093, 0.908886024095, -7.397638003508), (0.160885158256, 1.026321285082, 0.209358937095, 1.034525541044, 2.803164410067), (-0.248634024471, 0.95932274232, -0.200160245632, 0.96699142214, -2.68000059922), (0.136953611695, 1.022406013678, 0.185427390534, 1.030578971556, 2.48273834883), (0.05721538711, 1.009360605612, 0.105689165948, 1.017429280486, 1.415101321329), (-0.048473778839, 0.992069547212, 0.0, 1.0, 0.0), (0.083948337025, 1.013734194844, 0.132422115864, 1.021837831524, 1.773036142836), (-0.434650258995, 0.928889939245, -0.386176480156, 0.936315343875, -5.170623142241), (0.274620903248, 1.04492878748, 0.323094682086, 1.05328178898, 4.326003592074), (-0.228391758322, 0.962634436598, -0.179917979484, 0.970329589597, -2.408971328464), (0.019902159428, 1.003256051818, 0.068375938267, 1.011275927819, 0.915504249847), (-0.084534800078, 0.986169858075, -0.03606102124, 0.994053149647, -0.482830934911), (-0.213529448634, 0.965065954176, -0.165055669796, 0.972780544356, -2.209975774957), (0.14589805868, 1.023869351512, 0.194371837518, 1.03205400709, 2.602498010404), (0.152125672072, 1.024888207379, 0.20059945091, 1.033081007536, 2.685881239524), (0.134068897892, 1.021934066015, 0.182542676731, 1.030103251216, 2.444114122042), (0.238145598057, 1.03896132027, 0.286619376895, 1.047266618747, 3.837625695358), (0.184482192052, 1.030181829214, 0.23295597089, 1.038416945777, 3.119111587846), (0.252473635944, 1.04130542941, 0.300947414782, 1.049629466338, 4.029467736727), (-6.037672908443, 0.012218954317, -5.989199129604, 0.012316630776, -80.191034965426), (0.23537298287, 1.038507712271, 0.283846761709, 1.046809384674, 3.80050238779), (-6.081237152492, 0.005091715861, -6.032763373653, 0.005132418261, -80.774328614906), (-4.700786907743, 0.230937436049, -4.652313128904, 0.232783514723, -62.291100482196), (-0.577690216235, 0.905488181535, -0.529216437397, 0.912726516079, -7.085824484574), (-6.019151724886, 0.015249074421, -5.970677946048, 0.015370973198, -79.94304974302)], [(55.363120125424, 1.827578215845, 53.077203929033, 1.767192710027), (53.768917226873, 1.803747774434, 51.483001030483, 1.744149656672), (64.253372458864, 1.960471361098, 61.967456262473, 1.895694896948), (114.682513718101, 2.71429554325, 112.396597521711, 2.624611770541), (80.511444023072, 2.203500038451, 78.225527826681, 2.130693598082), (54.102250560206, 1.808730503093, 51.816334363816, 1.748967749646), (54.102250560206, 1.808730503093, 51.816334363816, 1.748967749646), (65.012362919757, 1.971816891662, 62.726446723367, 1.906665556769), (74.026225872756, 2.106557791445, 71.740309676365, 2.036954446063), (48.870747454563, 1.730529021736, 46.584831258173, 1.673350144572), (42.978793770083, 1.642455002298, 40.692877573692, 1.588186202617), (-50.046486925309, 0.251895805996, -52.3324031217, 0.243572848584), (-61.597760039762, 0.079225227222, -63.883676236152, 0.076607525075), (-66.616850563389, 0.004198928645, -68.90276675978, 0.004060190709)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948, 8.0, 8, 8, 0.117647058824), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091, 7.0, 7, 7, 0.147977941176), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352, 7.0, 7, 7, 0.135110294118), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198, 6.9, 6, 7, 0.126838235294), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096, 6.0, 6, 6, 0.096507352941), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119, 6.0, 6, 6, 0.016544117647), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617, 6.0, 6, 6, 0.038602941176), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688, 6.0, 6, 6, 0.044117647059), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771, 5.0, 5, 5, 0.041360294118), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771, 0.0, 0, 0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0, 4.857142857143, 4, 5, 0.235294117647)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 6, '010100', 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.049474436921, 0.001000658082, 8, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, 0.048969435582, 0.000495656743, 8), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 7, '1000010', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('Path', 8, 0.022471910112, 6, '010101', 0.085291891892, 0.020292300035, 6.112676056338, 0.000316505776, 1.000051781276, 6.065282957646, 0.001397185922, 0.047393098692, -0.001080680146, 8, 6.091954022989, -0.020405527573, 0.996661595673, 6.044616580071, -0.019269191652, 0.047337442917, -0.001136335921, 8), ('REQUIRED', 11, 0.030898876404, 5, '00010', 0.107436488872, 0.025560852487, 6.115492957746, 0.003133407185, 1.000512634631, 6.066651834577, 0.002766062854, 0.04884112317, 0.000367344331, 8, 6.101449275362, -0.010910275199, 0.998215046888, 6.052006120113, -0.01187965161, 0.049443155249, 0.000969376411, 8), ('_', 3, 0.008426966292, 7, '1000101', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('append', 16, 0.044943820225, 5, '00011', 0.139431101511, 0.033172880603, 6.115492957746, 0.003133407185, 1.000512634631, 6.0682354239, 0.004349652177, 0.047257533847, -0.001216244992, 8, 6.117647058824, 0.005287508262, 1.000865051903, 6.072279857636, 0.008394085913, 0.045367201187, -0.003106577651, 8), ('args', 4, 0.011235955056, 7, '1000111', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('artifacts', 4, 0.011235955056, 7, '1001000', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('base', 5, 0.01404494382, 6, '010110', 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.049474436921, 0.001000658082, 8, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, 0.048969435582, 0.000495656743, 8), ('bool', 3, 0.008426966292, 7, '1001001', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('check', 5, 0.01404494382, 6, '010111', 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.049474436921, 0.001000658082, 8, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, 0.048969435582, 0.000495656743, 8), ('documented', 3, 0.008426966292, 7, '1001101', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('dst', 3, 0.008426966292, 7, '1001110', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('errors', 23, 0.064606741573, 4, '0000', 0.176986066975, 0.04210780525, 6.118309859155, 0.005950308593, 1.000973487987, 6.069750320557, 0.005864548834, 0.048559538597, 8.5759759e-05, 8, 6.162162162162, 0.0498026116, 1.008147853736, 6.113384848449, 0.049499076726, 0.048777313713, 0.000303534875, 8), ('failures', 5, 0.01404494382, 6, '011000', 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.049474436921, 0.001000658082, 8, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, 0.048969435582, 0.000495656743, 8), ('findall', 3, 0.008426966292, 7, '1010010', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('list', 7, 0.019662921348, 6, '011001', 0.077256022676, 0.018380438714, 6.112676056338, 0.000316505776, 1.000051781276, 6.064700405264, 0.000814633541, 0.047975651074, -0.000498127764, 8, 6.091690544413, -0.020669006149, 0.996618489803, 6.043168377395, -0.020717394328, 0.048522167017, 4.8388179e-05, 8), ('main', 5, 0.01404494382, 6, '011010', 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.049474436921, 0.001000658082, 8, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, 0.048969435582, 0.000495656743, 8), ('missing', 4, 0.011235955056, 7, '1011000', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('name', 4, 0.011235955056, 7, '1011001', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('needle', 3, 0.008426966292, 7, '1011010', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('ok', 9, 0.025280898876, 5, '00100', 0.092975717364, 0.022120404542, 6.115492957746, 0.003133407185, 1.000512634631, 6.065792280089, 0.001906508366, 0.049700677657, 0.001226898819, 8, 6.095100864553, -0.017258686008, 0.997176428208, 6.046606141692, -0.017279630031, 0.048494722861, 2.0944023e-05, 8), ('parser', 4, 0.011235955056, 7, '1011100', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('path', 8, 0.022471910112, 6, '011011', 0.085291891892, 0.020292300035, 6.112676056338, 0.000316505776, 1.000051781276, 6.065282957646, 0.001397185922, 0.047393098692, -0.001080680146, 8, 6.091954022989, -0.020405527573, 0.996661595673, 6.044616580071, -0.019269191652, 0.047337442917, -0.001136335921, 8), ('print', 7, 0.019662921348, 6, '011100', 0.077256022676, 0.018380438714, 6.112676056338, 0.000316505776, 1.000051781276, 6.064700405264, 0.000814633541, 0.047975651074, -0.000498127764, 8, 6.091690544413, -0.020669006149, 0.996618489803, 6.043168377395, -0.020717394328, 0.048522167017, 4.8388179e-05, 8), ('published', 3, 0.008426966292, 7, '1011111', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('rcl_hits', 4, 0.011235955056, 7, '1100000', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('re', 5, 0.01404494382, 6, '011101', 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.049474436921, 0.001000658082, 8, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, 0.048969435582, 0.000495656743, 8), ('read', 6, 0.016853932584, 6, '011110', 0.068817493173, 0.016372778094, 6.112676056338, 0.000316505776, 1.000051781276, 6.064019912531, 0.000134140808, 0.048656143807, 0.000182364968, 8, 6.091428571429, -0.020930979133, 0.996575630252, 6.042331135586, -0.021554636137, 0.049097435843, 0.000623657004, 8), ('read_text', 3, 0.008426966292, 7, '1100001', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('rel', 16, 0.044943820225, 5, '00101', 0.139431101511, 0.033172880603, 6.115492957746, 0.003133407185, 1.000512634631, 6.0682354239, 0.004349652177, 0.047257533847, -0.001216244992, 8, 6.117647058824, 0.005287508262, 1.000865051903, 6.072279857636, 0.008394085913, 0.045367201187, -0.003106577651, 8), ('replace', 3, 0.008426966292, 7, '1100010', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('root', 15, 0.042134831461, 5, '00110', 0.133435977377, 0.031746545051, 6.115492957746, 0.003133407185, 1.000512634631, 6.067964294208, 0.004078522485, 0.047528663538, -0.0009451153, 8, 6.114369501466, 0.002009950904, 1.00032883388, 6.067544621821, 0.003658850097, 0.046824879646, -0.001648899193, 8), ('s', 5, 0.01404494382, 6, '011111', 0.059908607, 0.014253212128, 6.112676056338, 0.000316505776, 1.000051781276, 6.063201619417, -0.000684152306, 0.049474436921, 0.001000658082, 8, 6.091168091168, -0.021191459394, 0.996533014915, 6.042198655586, -0.021687116137, 0.048969435582, 0.000495656743, 8), ('sdf', 4, 0.011235955056, 7, '1100100', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('self_test', 3, 0.008426966292, 7, '1100110', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('set', 3, 0.008426966292, 7, '1100111', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('shutil', 3, 0.008426966292, 7, '1101000', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('sorted', 9, 0.025280898876, 5, '00111', 0.092975717364, 0.022120404542, 6.115492957746, 0.003133407185, 1.000512634631, 6.065792280089, 0.001906508366, 0.049700677657, 0.001226898819, 8, 6.095100864553, -0.017258686008, 0.997176428208, 6.046606141692, -0.017279630031, 0.048494722861, 2.0944023e-05, 8), ('str', 13, 0.036516853933, 5, '01000', 0.120870106332, 0.028756924118, 6.115492957746, 0.003133407185, 1.000512634631, 6.067360847171, 0.003475075448, 0.048132110575, -0.000341668263, 8, 6.107871720117, -0.004487830445, 0.99926577774, 6.05905587301, -0.004829898713, 0.048815847106, 0.000342068268, 8), ('subscribed', 3, 0.008426966292, 7, '1101001', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('target', 3, 0.008426966292, 7, '1101011', 0.040249874513, 0.009576086447, 6.10985915493, -0.002500395632, 0.99959092792, 6.060793864566, -0.003091907158, 0.049065290364, 0.000591511525, 8, 6.093484419263, -0.018875131298, 0.996911973004, 6.044649361406, -0.019236410317, 0.048835057857, 0.000361279019, 8), ('tmp', 4, 0.011235955056, 7, '1101101', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8), ('warnings', 13, 0.036516853933, 5, '01001', 0.120870106332, 0.028756924118, 6.115492957746, 0.003133407185, 1.000512634631, 6.067360847171, 0.003475075448, 0.048132110575, -0.000341668263, 8, 6.107871720117, -0.004487830445, 0.99926577774, 6.05905587301, -0.004829898713, 0.048815847106, 0.000342068268, 8), ('work', 4, 0.011235955056, 6, '100000', 0.050434116514, 0.011999079885, 6.10985915493, -0.002500395632, 0.99959092792, 6.062174780046, -0.001710991677, 0.047684374883, -0.000789403955, 8, 6.090909090909, -0.021450459653, 0.996490641711, 6.042903872357, -0.020981899366, 0.048005218552, -0.000468560287, 8)], (45, (-0.01604872058, -0.018875131298, -0.021450459653, 0.0498026116), (-0.000559863551, -0.002500395632, -0.002500395632, 0.005950308593)), ((39, 2, 0, 0, 3, 1), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'subscribed', 'target', 'tmp', 'work'], ['str', 'warnings'], [], [], ['append', 'rel', 'root'], ['errors']), [('errors', 23, 0.0498026116, 0.005950308593), ('append', 16, 0.005287508262, 0.003133407185), ('rel', 16, 0.005287508262, 0.003133407185), ('root', 15, 0.002009950904, 0.003133407185), ('str', 13, -0.004487830445, 0.003133407185), ('warnings', 13, -0.004487830445, 0.003133407185), ('REQUIRED', 11, -0.010910275199, 0.003133407185), ('ok', 9, -0.017258686008, 0.003133407185), ('sorted', 9, -0.017258686008, 0.003133407185), ('Path', 8, -0.020405527573, 0.000316505776)], [('_', 3, -0.018875131298, -0.002500395632), ('bool', 3, -0.018875131298, -0.002500395632), ('documented', 3, -0.018875131298, -0.002500395632), ('dst', 3, -0.018875131298, -0.002500395632), ('findall', 3, -0.018875131298, -0.002500395632), ('needle', 3, -0.018875131298, -0.002500395632), ('published', 3, -0.018875131298, -0.002500395632), ('read_text', 3, -0.018875131298, -0.002500395632), ('replace', 3, -0.018875131298, -0.002500395632), ('self_test', 3, -0.018875131298, -0.002500395632)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-huffman inventory")
 if any("identifier-huffman" in t for t in md_texts): p.append("md identifier-huffman anchor divergence")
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
  self.assertTrue(problems(src,["identifier-huffman"]))
if __name__=="__main__": unittest.main()
