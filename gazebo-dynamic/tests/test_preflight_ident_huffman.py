import ast,collections,math,os,unittest
# Distinct case-sensitively; Huffman optimal prefix-code length/redundancy profile.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (4.675335820348, 6.745083802506, 2.030472547822, 107.268584017277, 0.90725233273, 0.09274766727, 0.47795577415, 6.782729805014, 4870, 0.037646002508, 0.00555027306, 0.99444972694, 1.005581250524, 1.0, 0.0, 9, 4, 8.0, 8.0, 1.085905498395, 6.782729805014, 2.345551322538, 1.531519285722, 4870, 172, 7.236768802228, 0.491684999722, 0.7255859375, 84, 0.485549132948, 0.454038997214, 89, 0.514450867052, 0.545961002786, 0, 0.0, 0, 0.485549132948, 0.454038997214, 8, 8, 1.217270194986, 1.179466119097, 874, 874), ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'allow_unbuilt_plugin', 'any', 'argparse', 'asdict', 'build_parser', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], ['Check', 'checks'], [2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 10, 10, 10, 10, 12, 12, 12, 12, 12, 12, 12, 12, 12, 14, 14, 14, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 17, 20, 20, 20, 20, 22, 24, 24, 24, 24, 24, 25, 27, 28, 30, 32, 32, 32, 32, 32, 32, 33, 39, 40, 41, 44, 47, 48, 48, 52, 58, 64, 64, 64, 66, 79, 84, 91, 96, 110, 128, 130, 163, 187, 238, 293, 425, 718], [(4, 2, 0.011560693642, 0.105849582173, 0.066339754508, 0.011560693642, 0.105849582173, 0.066339754508), (5, 4, 0.023121387283, 0.118384401114, 0.089070896264, 0.034682080925, 0.224233983287, 0.155410650772), (6, 12, 0.06936416185, 0.188022284123, 0.166769481293, 0.104046242775, 0.412256267409, 0.322180132065), (7, 22, 0.127167630058, 0.189415041783, 0.192033257768, 0.231213872832, 0.601671309192, 0.514213389833), (8, 67, 0.387283236994, 0.271587743733, 0.3178331819, 0.618497109827, 0.873259052925, 0.832046571733), (9, 66, 0.381502890173, 0.126740947075, 0.167953428267, 1.0, 1.0, 1.0)], [('checks', 43, 4, '0001', '0111'), ('Check', 33, 4, '0000', '0010'), ('root', 23, 5, '00110', '10010'), ('append', 22, 5, '00101', '10000'), ('str', 21, 5, '00111', '01101'), ('FAIL', 19, 5, '00100', '01000'), ('WARN', 14, 6, '010010', '110011'), ('PASS', 13, 6, '010000', '110001'), ('group', 13, 6, '010110', '110010'), ('Path', 12, 6, '010001', '100011')], [('ImportError', 1, 9, '111000011', '000110000'), ('Iterable', 1, 9, '111000100', '000110001'), ('ModuleNotFoundError', 1, 9, '111000101', '000110010'), ('ParseError', 1, 9, '111000111', '000110011'), ('SystemExit', 1, 9, '111001011', '000110100'), ('X_OK', 1, 9, '111001111', '000110101'), ('__class__', 1, 9, '111010000', '000110110'), ('__file__', 1, 9, '111010001', '000110111'), ('access', 1, 9, '111010011', '000111000'), ('allow_unbuilt_plugin', 1, 9, '111010100', '000111001')], [(6.998877665544, 0.028683462161, 9, 1.0, 0.21614786053, 1.031867384776), (6.904909881914, 0.029306076451, 9, 1.0, 0.1221800769, 1.018013407642), (6.784422809458, 0.037550085629, 9, 1.0, 0.001693004444, 1.000249605173), (6.793578029767, 0.037079413295, 9, 1.0, 0.010848224754, 1.001599389194), (6.896559164023, 0.029594548744, 9, 1.0, 0.113829359009, 1.016782234039), (6.782729805014, 0.037646002508, 9, 1.0, 0.0, 1.0), (6.716732542819, 0.032779901231, 10, 1.0, -0.065997262194, 0.990269808161, 4), (6.645011283421, 0.026743958187, 10, 1.0, -0.137718521593, 0.979695708726), (6.472144846797, 0.032993679652, 9, 1.0, -0.310584958217, 0.954209445585), (6.527326440177, 0.033175530466, 8, 1.0, -0.255403364837, 0.962345048059), (7.455737704918, 0.06864604296, 8, 1.0, 0.673007899904, 1.099223751978), (7.265432098765, 0.038680925472, 9, 1.0, 0.482702293752, 1.071166375136), (7.066555740433, 0.022463002719, 9, 1.0, 0.283825935419, 1.041845384318), (6.902503293808, 0.03718091284, 9, 1.0, 0.119773488794, 1.0176585965)], 0.6107434329284556, [(6.782729805014, 6.782729805014), (41, 1.826470493417, 1.316193675564), (132, 1.389106073224, 1.316193675564)], [(6.78859527121, 0.005865466196, 1.000864764831, 6.750906410946, 0.00582260844, 4.2857756e-05, 9), (6.776847977685, -0.005881827329, 0.999132822993, 6.739247754887, -0.005836047619, -4.577971e-05, 9)], (4.380917570216, 4.756454133351, 4.57204927698, 4.780876708803, 4.759817162086, 4.675335820348, 4.757719597974, 4.475313892758, 4.833564318151, 4.566162277495, 4.739558397421, 4.665258518627, 4.573492396542, 4.822568183413, 4.795112979122, 4.785441838816, 4.811940348141, 4.793730923594, 4.876934661391, 0.040281251604, 4.836217524989, 0.015355250192, 0.984644749808, 4.176297831374, 0.059888579387, 190.15306122449, 189.4, 190.446276393227, 307.825757575758, 251.544137492994, 174, 174, 213.942896935933, 206.033331002358, 196.320041892791, 183.477104874446, 26.153850207033, 6.456302657957, 0.240947075209, 0.236994219653, 0.28323699422, 0.763005780347, 0.057103064067, 0.136490250696), [(-0.46240175192, 0.931826600025, -0.424755749412, 0.937027357725, -7.30906410325), (0.079382985388, 1.011703692712, 0.117028987895, 1.017350264477, 2.013798225568), (-0.186656986415, 0.972480551079, -0.149010983907, 0.977908208664, -2.564134411302), (0.114617313878, 1.016898404798, 0.152263316386, 1.022573969552, 2.620099531505), (0.084234810266, 1.012419013095, 0.121880812774, 1.018069577242, 2.097286910775), (-0.037646002508, 0.99444972694, 0.0, 1.0, 0.0), (0.081208664924, 1.011972858607, 0.118854667432, 1.017620932654, 2.045213948088), (-0.326216645511, 0.951904814892, -0.288570643003, 0.957217634139, -4.965633380939), (0.1906294666, 1.028105124644, 0.228275469108, 1.03384323691, 3.928092884478), (-0.195150131378, 0.971228378988, -0.15750412887, 0.976649047887, -2.71028179379), (0.055007590949, 1.008109948727, 0.092653593457, 1.013736462907, 1.594354060915), (-0.052184475726, 0.992306272367, -0.014538473218, 0.99784458227, -0.250173500568), (-0.184575004979, 0.972787504399, -0.146929002471, 0.978216875168, -2.528308325846), (0.174765397545, 1.025766233149, 0.212411400053, 1.031491291476, 3.655108945308), (0.135155910468, 1.019926477149, 0.172801912976, 1.025618942334, 2.973521278643), (0.121203404308, 1.017869413613, 0.158849406816, 1.023550397811, 2.733430915973), (0.159432672302, 1.023505679407, 0.19707867481, 1.029218121017, 3.391268204292), (0.133162025811, 1.019632512224, 0.170808028319, 1.025323336718, 2.939211135014), (0.253199645714, 1.037330050436, 0.290845648221, 1.043119649323, 5.004780959279), (-6.724616243084, 0.00856787217, -6.686970240576, 0.008615691611, -115.067292703047), (0.194457234949, 1.028669465029, 0.232103237456, 1.03441072702, 3.99395992518), (-6.76057686171, 0.003266080758, -6.722930859202, 0.003284309573, -115.686091782503), (-5.362187707429, 0.209435159357, -5.324541704921, 0.210604069449, -91.623048529806), (-0.757605634415, 0.888303727821, -0.719959631908, 0.893261573468, -12.388840194979), (-6.696328848526, 0.012738375104, -6.658682846018, 0.012809471167, -114.580532063726)], [(82.884477207213, 1.772681749895, 80.048547349416, 1.72702330297), (82.131415982723, 1.765661416482, 79.295486124927, 1.720183790239), (83.17769237595, 1.775415217214, 80.341762518154, 1.729686365169), (200.55717355848, 2.869672983902, 197.721243700684, 2.795759653642), (144.275553475717, 2.344993548647, 141.439623617921, 2.284594233606), (66.731415982723, 1.622096549461, 63.895486124927, 1.580316681634), (66.731415982723, 1.622096549461, 63.895486124927, 1.580316681634), (106.674312918656, 1.994459970698, 103.83838306086, 1.94308924681), (98.764746985081, 1.920723880994, 95.928817127285, 1.871252356067), (89.051457875514, 1.830172773243, 86.215528017718, 1.783033546795), (76.208520857169, 1.710445854724, 73.372590999373, 1.666390399604), (-81.114733810244, 0.243816495264, -83.95066366804, 0.237536584892), (-100.81228135932, 0.060188196918, -103.648211217116, 0.058637947081), (-107.027636942068, 0.002246203559, -109.863566799865, 0.002188348749)], [(1, 41, 0.236994219653, 0.057103064067, 0.236994219653, 0.057103064067, 0.080322906753, 0.080322906753, 9.0, 9, 9, 0.075770020534), (2, 49, 0.28323699422, 0.136490250696, 0.520231213873, 0.193593314763, 0.171755822167, 0.25207872892, 8.510204081633, 8, 9, 0.171252566735), (3, 25, 0.14450867052, 0.104456824513, 0.664739884393, 0.298050139276, 0.122386839925, 0.374465568845, 8.0, 8, 8, 0.123203285421), (4, 18, 0.104046242775, 0.100278551532, 0.768786127168, 0.398328690808, 0.111321041321, 0.485786610167, 8.0, 8, 8, 0.118275154004), (5, 8, 0.046242774566, 0.055710306407, 0.815028901734, 0.454038997214, 0.059186091899, 0.544972702066, 7.0, 7, 7, 0.05749486653), (6, 5, 0.028901734104, 0.041782729805, 0.843930635838, 0.495821727019, 0.042760190279, 0.587732892345, 7.0, 7, 7, 0.043121149897), (7, 6, 0.034682080925, 0.058495821727, 0.878612716763, 0.554317548747, 0.057935598369, 0.645668490714, 7.0, 7, 7, 0.060369609856), (8, 3, 0.017341040462, 0.033426183844, 0.895953757225, 0.587743732591, 0.032151377221, 0.677819867935, 7.0, 7, 7, 0.034496919918), (9, 1, 0.005780346821, 0.012534818942, 0.901734104046, 0.600278551532, 0.011740984002, 0.689560851937, 6.0, 6, 6, 0.011088295688), (10, 5, 0.028901734104, 0.069637883008, 0.93063583815, 0.66991643454, 0.063658372055, 0.753219223992, 6.0, 6, 6, 0.06160164271), ('>10', 12, 0.06936416185, 0.33008356546, 1.0, 1.0, 0.246780776008, 1.0, 5.333333333333, 4, 6, 0.243326488706)], [('Check', 33, 0.045961002786, 4, '0000', 0.14155814241, 0.030277641617, 6.786610878661, 0.003881073647, 1.000572199359, 6.748264499571, 0.003180697065, 0.03834637909, 0.000700376582, 9, 6.823357664234, 0.04062785922, 1.00598989793, 6.788085771794, 0.043001969288, 0.035271892439, -0.002374110069, 9), ('FAIL', 19, 0.026462395543, 5, '00100', 0.096112230094, 0.020557289099, 6.785216178522, 0.002486373508, 1.000366574164, 6.747130562041, 0.002046759535, 0.038085616481, 0.000439613973, 9, 6.785407725322, 0.002677920308, 1.000394814534, 6.747305510425, 0.002221707919, 0.038102214897, 0.000456212389, 9), ('Optional', 3, 0.004178272981, 8, '10011100', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('PASS', 13, 0.018105849582, 6, '010000', 0.072631981547, 0.015535136798, 6.783821478382, 0.001091673368, 1.000160948969, 6.746341431773, 0.001257629266, 0.03748004661, -0.000165955898, 9, 6.774468085106, -0.008261719908, 0.99878194766, 6.736382627783, -0.008701174723, 0.038085457323, 0.000439454816, 9), ('Path', 12, 0.016713091922, 6, '010001', 0.068382667174, 0.014626257835, 6.783821478382, 0.001091673368, 1.000160948969, 6.746173559913, 0.001089757407, 0.03764791847, 1.915962e-06, 9, 6.773371104816, -0.009358700198, 0.998620216275, 6.735083262681, -0.010000539825, 0.038287842135, 0.000641839627, 9), ('WARN', 14, 0.019498607242, 6, '010010', 0.076774054808, 0.016421078134, 6.783821478382, 0.001091673368, 1.000160948969, 6.746496363775, 0.001412561269, 0.037325114607, -0.000320887901, 9, 6.775568181818, -0.007161623196, 0.99894413851, 6.737846384011, -0.007237418495, 0.037721797807, 7.5795299e-05, 9), ('action', 4, 0.005571030641, 8, '10011101', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('add_argument', 5, 0.006963788301, 7, '0111000', 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, 0.038144657283, 0.000498654775, 9, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, 0.037935048579, 0.000289046071, 9), ('allow_unbuilt', 4, 0.005571030641, 8, '10011110', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('append', 22, 0.030640668524, 5, '00101', 0.106795816915, 0.022842384166, 6.785216178522, 0.002486373508, 1.000366574164, 6.747433012532, 0.002349210026, 0.03778316599, 0.000137163482, 9, 6.793103448276, 0.010373643262, 1.001529420095, 6.754449992292, 0.009366189786, 0.038653455984, 0.001007453476, 9), ('arg', 3, 0.004178272981, 8, '10011111', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('args', 7, 0.009749303621, 7, '0111001', 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, 0.037402580608, -0.000243421899, 9, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, 0.037753448174, 0.000107445666, 9), ('argv', 3, 0.004178272981, 8, '10100000', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('attrib', 3, 0.004178272981, 8, '10100001', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('b', 7, 0.009749303621, 7, '0111010', 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, 0.037402580608, -0.000243421899, 9, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, 0.037753448174, 0.000107445666, 9), ('base', 3, 0.004178272981, 8, '10100010', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('bool', 4, 0.005571030641, 8, '10100011', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('c', 6, 0.008356545961, 7, '0111011', 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, 0.037739505183, 9.3502675e-05, 9, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, 0.038015444148, 0.00036944164, 9), ('cand', 4, 0.005571030641, 8, '10100100', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('candidates', 4, 0.005571030641, 8, '10100101', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('check', 10, 0.013927576602, 6, '010011', 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.038032641298, 0.00038663879, 9, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, 0.038156728359, 0.000510725851, 9), ('checks', 43, 0.059888579387, 4, '0001', 0.168602488154, 0.03606211289, 6.786610878661, 0.003881073647, 1.000572199359, 6.748804313737, 0.003720511231, 0.037806564924, 0.000160562417, 9, 6.865185185185, 0.082455380171, 1.012156665906, 6.826936892481, 0.081853089975, 0.038248292704, 0.000602290196, 9), ('colour', 7, 0.009749303621, 7, '0111100', 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, 0.037402580608, -0.000243421899, 9, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, 0.037753448174, 0.000107445666, 9), ('counts', 10, 0.013927576602, 6, '010100', 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.038032641298, 0.00038663879, 9, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, 0.038156728359, 0.000510725851, 9), ('detail', 10, 0.013927576602, 6, '010101', 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.038032641298, 0.00038663879, 9, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, 0.038156728359, 0.000510725851, 9), ('diffuse', 4, 0.005571030641, 8, '10100110', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('exc', 4, 0.005571030641, 8, '10100111', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('expected', 5, 0.006963788301, 7, '0111101', 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, 0.038144657283, 0.000498654775, 9, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, 0.037935048579, 0.000289046071, 9), ('failed', 5, 0.006963788301, 7, '0111110', 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, 0.038144657283, 0.000498654775, 9, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, 0.037935048579, 0.000289046071, 9), ('found', 3, 0.004178272981, 8, '10101010', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('g', 6, 0.008356545961, 7, '0111111', 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, 0.037739505183, 9.3502675e-05, 9, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, 0.038015444148, 0.00036944164, 9), ('get', 4, 0.005571030641, 8, '10101011', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('group', 13, 0.018105849582, 6, '010110', 0.072631981547, 0.015535136798, 6.783821478382, 0.001091673368, 1.000160948969, 6.746341431773, 0.001257629266, 0.03748004661, -0.000165955898, 9, 6.774468085106, -0.008261719908, 0.99878194766, 6.736382627783, -0.008701174723, 0.038085457323, 0.000439454816, 9), ('help', 5, 0.006963788301, 7, '1000000', 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, 0.038144657283, 0.000498654775, 9, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, 0.037935048579, 0.000289046071, 9), ('hint', 5, 0.006963788301, 7, '1000001', 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, 0.038144657283, 0.000498654775, 9, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, 0.037935048579, 0.000289046071, 9), ('is_file', 10, 0.013927576602, 6, '010111', 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.038032641298, 0.00038663879, 9, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, 0.038156728359, 0.000510725851, 9), ('join', 3, 0.004178272981, 8, '10101111', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('len', 4, 0.005571030641, 8, '10110001', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('line', 3, 0.004178272981, 8, '10110010', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('lines', 6, 0.008356545961, 7, '1000010', 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, 0.037739505183, 9.3502675e-05, 9, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, 0.038015444148, 0.00036944164, 9), ('link', 7, 0.009749303621, 7, '1000011', 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, 0.037402580608, -0.000243421899, 9, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, 0.037753448174, 0.000107445666, 9), ('list', 12, 0.016713091922, 6, '011000', 0.068382667174, 0.014626257835, 6.783821478382, 0.001091673368, 1.000160948969, 6.746173559913, 0.001089757407, 0.03764791847, 1.915962e-06, 9, 6.773371104816, -0.009358700198, 0.998620216275, 6.735083262681, -0.010000539825, 0.038287842135, 0.000641839627, 9), ('m', 3, 0.004178272981, 8, '10110011', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('matched', 6, 0.008356545961, 7, '1000100', 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, 0.037739505183, 9.3502675e-05, 9, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, 0.038015444148, 0.00036944164, 9), ('minimum', 3, 0.004178272981, 8, '10110111', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('missing', 4, 0.005571030641, 8, '10111000', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('model', 3, 0.004178272981, 8, '10111001', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('name', 12, 0.016713091922, 6, '011001', 0.068382667174, 0.014626257835, 6.783821478382, 0.001091673368, 1.000160948969, 6.746173559913, 0.001089757407, 0.03764791847, 1.915962e-06, 9, 6.773371104816, -0.009358700198, 0.998620216275, 6.735083262681, -0.010000539825, 0.038287842135, 0.000641839627, 9), ('ok', 5, 0.006963788301, 7, '1000101', 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, 0.038144657283, 0.000498654775, 9, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, 0.037935048579, 0.000289046071, 9), ('os', 3, 0.004178272981, 8, '10111010', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('p', 4, 0.005571030641, 8, '10111011', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('parser', 7, 0.009749303621, 7, '1000110', 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, 0.037402580608, -0.000243421899, 9, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, 0.037753448174, 0.000107445666, 9), ('path', 10, 0.013927576602, 6, '011010', 0.059524853427, 0.012731674411, 6.783821478382, 0.001091673368, 1.000160948969, 6.745788837085, 0.000705034578, 0.038032641298, 0.00038663879, 9, 6.771186440678, -0.011543364336, 0.998298124108, 6.733029712319, -0.012054090187, 0.038156728359, 0.000510725851, 9), ('plugin', 4, 0.005571030641, 8, '10111110', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('print', 3, 0.004178272981, 8, '10111111', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('proc', 8, 0.011142061281, 7, '1000111', 0.050106161865, 0.01071712574, 6.782426778243, -0.000303026771, 0.999955323774, 6.745312630125, 0.000228827618, 0.037114148118, -0.00053185439, 9, 6.769014084507, -0.013715720507, 0.997977846545, 6.731817504412, -0.013266298094, 0.037196580095, -0.000449422413, 9), ('r', 7, 0.009749303621, 7, '1001000', 0.045144729721, 0.009655933062, 6.782426778243, -0.000303026771, 0.999955323774, 6.745024197634, -5.9604872e-05, 0.037402580608, -0.000243421899, 9, 6.769338959212, -0.013390845802, 0.998025743884, 6.731585511038, -0.013498291468, 0.037753448174, 0.000107445666, 9), ('readme', 3, 0.004178272981, 8, '11000000', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('rel', 9, 0.012534818942, 6, '011011', 0.054893043072, 0.011740984002, 6.783821478382, 0.001091673368, 1.000160948969, 6.745564805114, 0.000481002608, 0.038256673268, 0.00061067076, 9, 6.770098730606, -0.012631074407, 0.998137759461, 6.732308038576, -0.01277576393, 0.037790692031, 0.000144689523, 9), ('returncode', 4, 0.005571030641, 8, '11000101', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('rgb', 8, 0.011142061281, 7, '1001001', 0.050106161865, 0.01071712574, 6.782426778243, -0.000303026771, 0.999955323774, 6.745312630125, 0.000228827618, 0.037114148118, -0.00053185439, 9, 6.769014084507, -0.013715720507, 0.997977846545, 6.731817504412, -0.013266298094, 0.037196580095, -0.000449422413, 9), ('root', 23, 0.032033426184, 5, '00110', 0.110226229975, 0.023576109655, 6.785216178522, 0.002486373508, 1.000366574164, 6.74752450437, 0.002440701863, 0.037691674152, 4.5671644e-05, 9, 6.795683453237, 0.012953648223, 1.00190979865, 6.757046075386, 0.01196227288, 0.038637377851, 0.000991375344, 9), ('run', 4, 0.005571030641, 8, '11000111', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('s', 6, 0.008356545961, 7, '1001010', 0.039983649859, 0.008552038056, 6.782426778243, -0.000303026771, 0.999955323774, 6.744687273059, -0.000396529447, 0.037739505183, 9.3502675e-05, 9, 6.769662921348, -0.013066883666, 0.998073506679, 6.731647477201, -0.013436325305, 0.038015444148, 0.00036944164, 9), ('shutil', 3, 0.004178272981, 8, '11001000', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('spec', 4, 0.005571030641, 8, '11001001', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('st_size', 3, 0.004178272981, 8, '11001010', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('stat', 3, 0.004178272981, 8, '11001011', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('status', 5, 0.006963788301, 7, '1001011', 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, 0.038144657283, 0.000498654775, 9, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, 0.037935048579, 0.000289046071, 9), ('str', 21, 0.029247910864, 5, '00111', 0.103302074872, 0.022095113344, 6.785216178522, 0.002486373508, 1.000366574164, 6.747337160717, 0.002253358211, 0.037879017804, 0.000233015296, 9, 6.790530846485, 0.007801041471, 1.001150133014, 6.751958449588, 0.006874647082, 0.038572396897, 0.000926394389, 9), ('strict', 4, 0.005571030641, 8, '11001101', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('subprocess', 4, 0.005571030641, 8, '11001111', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('tail', 3, 0.004178272981, 8, '11010011', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('text', 5, 0.006963788301, 7, '1001100', 0.03458935694, 0.007398261487, 6.782426778243, -0.000303026771, 0.999955323774, 6.74428212096, -0.000801681546, 0.038144657283, 0.000498654775, 9, 6.769985974755, -0.012743830259, 0.998121135498, 6.732050926176, -0.01303287633, 0.037935048579, 0.000289046071, 9), ('tool', 4, 0.005571030641, 8, '11010101', 0.028914625114, 0.006184502296, 6.781032078103, -0.001697726911, 0.999749698579, 6.74377371374, -0.001310088766, 0.037258364363, -0.000387638145, 9, 6.770308123249, -0.012421681765, 0.998168630902, 6.732862933377, -0.012220869129, 0.037445189872, -0.000200812636, 9), ('tuple', 3, 0.004178272981, 8, '11010111', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('validator', 3, 0.004178272981, 8, '11011001', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('visual', 3, 0.004178272981, 8, '11011010', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('visuals', 3, 0.004178272981, 8, '11011011', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('w', 3, 0.004178272981, 8, '11011100', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('which', 3, 0.004178272981, 8, '11011101', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9), ('world', 8, 0.011142061281, 7, '1001101', 0.050106161865, 0.01071712574, 6.782426778243, -0.000303026771, 0.999955323774, 6.745312630125, 0.000228827618, 0.037114148118, -0.00053185439, 9, 6.769014084507, -0.013715720507, 0.997977846545, 6.731817504412, -0.013266298094, 0.037196580095, -0.000449422413, 9), ('wrong', 3, 0.004178272981, 8, '11011110', 0.022887983066, 0.004895473597, 6.781032078103, -0.001697726911, 0.999749698579, 6.74308999687, -0.001993805636, 0.037942081233, 0.000296078725, 9, 6.772027972028, -0.010701832986, 0.998422193823, 6.734185324556, -0.01089847795, 0.037842647472, 0.000196644964, 9)], (83, (-0.008977505544, -0.011543364336, -0.013715720507, 0.082455380171), (-0.000588688246, -0.001697726911, -0.001697726911, 0.003881073647)), ((71, 6, 0, 0, 2, 4), (['Optional', 'action', 'add_argument', 'allow_unbuilt', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'm', 'matched', 'minimum', 'missing', 'model', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], ['PASS', 'Path', 'WARN', 'group', 'list', 'name'], [], [], ['FAIL', 'str'], ['Check', 'append', 'checks', 'root']), [('checks', 43, 0.082455380171, 0.003881073647), ('Check', 33, 0.04062785922, 0.003881073647), ('root', 23, 0.012953648223, 0.002486373508), ('append', 22, 0.010373643262, 0.002486373508), ('str', 21, 0.007801041471, 0.002486373508), ('FAIL', 19, 0.002677920308, 0.002486373508), ('WARN', 14, -0.007161623196, 0.001091673368), ('PASS', 13, -0.008261719908, 0.001091673368), ('group', 13, -0.008261719908, 0.001091673368), ('Path', 12, -0.009358700198, 0.001091673368)], [('Optional', 3, -0.010701832986, -0.001697726911), ('arg', 3, -0.010701832986, -0.001697726911), ('argv', 3, -0.010701832986, -0.001697726911), ('attrib', 3, -0.010701832986, -0.001697726911), ('base', 3, -0.010701832986, -0.001697726911), ('found', 3, -0.010701832986, -0.001697726911), ('join', 3, -0.010701832986, -0.001697726911), ('line', 3, -0.010701832986, -0.001697726911), ('m', 3, -0.010701832986, -0.001697726911), ('minimum', 3, -0.010701832986, -0.001697726911)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-huffman inventory")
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
