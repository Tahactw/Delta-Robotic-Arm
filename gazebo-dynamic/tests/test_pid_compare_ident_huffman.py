import ast,collections,math,os,unittest
# Distinct case-sensitively; Huffman optimal prefix-code length/redundancy profile.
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (4.630596852896, 6.680539116029, 2.011042661131, 102.575268189636, 0.92789488133, 0.07210511867, 0.359835733883, 6.700636942675, 3156, 0.020097826646, 0.002999390479, 0.997000609521, 1.003008413887, 1.0, 0.0, 9, 5, 7.714285714286, 8.0, 1.183790751872, 6.700636942675, 1.487876452053, 1.219785412297, 3156, 146, 7.04033970276, 0.359800586731, 0.79296875, 37, 0.251700680272, 0.339702760085, 110, 0.748299319728, 0.660297239915, 0, 0.0, 0, 0.251700680272, 0.339702760085, 8, 8, 1.299363057325, 1.19391634981, 612, 612), ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], ['_', 'p', 'r', 'rows', 'x'], [2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 7, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 8, 10, 10, 12, 12, 12, 12, 12, 12, 12, 12, 12, 13, 14, 15, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 17, 18, 19, 22, 24, 24, 24, 24, 25, 29, 31, 32, 32, 32, 32, 32, 35, 36, 37, 46, 48, 49, 60, 64, 64, 67, 73, 94, 109, 128, 140, 203, 268, 471], [(5, 5, 0.034013605442, 0.171974522293, 0.124723709873, 0.034013605442, 0.171974522293, 0.124723709873), (6, 21, 0.142857142857, 0.312101910828, 0.28251070062, 0.176870748299, 0.484076433121, 0.407234410493), (7, 37, 0.251700680272, 0.269639065817, 0.285751052116, 0.428571428571, 0.753715498938, 0.692985462609), (8, 32, 0.21768707483, 0.135881104034, 0.160269471174, 0.646258503401, 0.889596602972, 0.853254933783), (9, 52, 0.353741496599, 0.110403397028, 0.146745066217, 1.0, 1.0, 1.0)], [('r', 18, 5, '00010', '11011'), ('rows', 18, 5, '00011', '11100'), ('x', 18, 5, '00100', '11101'), ('_', 15, 5, '00000', '01101'), ('p', 12, 5, '00001', '00001'), ('axes', 9, 6, '001100', '110101'), ('col', 9, 6, '001101', '111100'), ('path', 9, 6, '010111', '111101'), ('t', 9, 6, '011101', '111110'), ('ki', 8, 6, '010001', '011101')], [('ArgumentParser', 1, 9, '111001100', '101110100'), ('DictReader', 1, 9, '111001101', '101110101'), ('FeedforwardParams', 1, 9, '111001110', '101110110'), ('TorqueController', 1, 9, '111001111', '101110111'), ('__file__', 1, 9, '111010000', '101111000'), ('__name__', 1, 9, '111010001', '101111001'), ('action', 1, 9, '111010010', '101111010'), ('alpha', 1, 9, '111010011', '101111011'), ('append', 1, 9, '111010100', '101111100'), ('argparse', 1, 9, '111010101', '101111101')], [(6.917475728155, 0.02781702042, 8, 1.0, 0.21683878548, 1.032360921407), (6.835629017447, 0.029380048509, 9, 1.0, 0.134992074772, 1.020146155646), (6.702784503632, 0.020118738216, 9, 1.0, 0.002147560957, 1.000320501017), (6.715007460264, 0.020335459463, 9, 1.0, 0.014370517589, 1.002144649488), (6.801741843234, 0.026231840011, 9, 1.0, 0.101104900559, 1.015088849228), (6.700636942675, 0.020097826646, 9, 1.0, 0.0, 1.0), (6.512428298279, 0.028936405362, 9, 1.0, -0.188208644396, 0.971911827785, 3), (6.595060145514, 0.026435019342, 9, 1.0, -0.105576797161, 0.984243766964), (6.072186836518, 0.020995629923, 8, 1.0, -0.628450106157, 0.906210392902), (6.27446300716, 0.035613105484, 8, 1.0, -0.426173935515, 0.936397996316), (7.157024793388, 0.023285523056, 8, 1.0, 0.456387850713, 1.068111114603), (6.98927613941, 0.039896720855, 9, 1.0, 0.288639196735, 1.043076382022), (6.820454545455, 0.027838769752, 9, 1.0, 0.119817602779, 1.017881524369), (6.875717017208, 0.024303775642, 8, 1.0, 0.175080074533, 1.026128870439)], 0.589523980963135, [(6.700636942675, 6.700636942675), (52, 1.695829824712, 1.342696615205), (95, 1.471413721138, 1.342696615205)], [(6.709745762712, 0.009108820037, 1.001359396146, 6.688257907587, 0.007718791557, 0.001390028479, 9), (6.693617021277, -0.007019921399, 0.998952350133, 6.672793995676, -0.007745120353, 0.000725198955, 9)], (4.154426064184, 4.833943305987, 4.496023762013, 4.758622412877, 4.69642565559, 4.630596852896, 4.746460826917, 4.26450444552, 4.886872009825, 4.491152506889, 4.663814925943, 4.592646622341, 4.50082481331, 4.793206185823, 4.785586237185, 4.77099183531, 4.844894625796, 4.809592764349, 4.85588447913, 0.043396882595, 4.854478391257, 0.013680969704, 0.986319030296, 4.291749484539, 0.03821656051, 189.25, 187.181818181818, 207.647010433275, 263.641104294479, 218.665144648153, 177, 177, 198.889596602972, 218.872466910602, 171.821592582706, 165.243436754177, 23.721099295845, 6.773402460486, 0.312101910828, 0.353741496599, 0.21768707483, 0.646258503401, 0.110403397028, 0.135881104034), [(-0.707067062136, 0.894477634263, -0.68696923549, 0.897168593199, -10.972465307198), (0.27326909281, 1.040782554725, 0.293366919456, 1.043913659416, 4.685738719751), (-0.2142457575, 0.968026060905, -0.194147930854, 0.97093828395, -3.100985205304), (0.164604013846, 1.024565427922, 0.184701840492, 1.027647744783, 2.950109600651), (0.074873060548, 1.011174021394, 0.094970887194, 1.014216051361, 1.516901647258), (-0.020097826646, 0.997000609521, 0.0, 1.0, 0.0), (0.147058554091, 1.021946951514, 0.167156380737, 1.025021390914, 2.669868596382), (-0.548257527275, 0.918178296785, -0.528159700629, 0.920940557123, -8.435914874227), (0.349629071358, 1.052178483083, 0.369726898004, 1.055343871442, 5.905381714205), (-0.22127349311, 0.96697724485, -0.201175666464, 0.969886312621, -3.213234169575), (0.027825722607, 1.004152698146, 0.047923549253, 1.007173605067, 0.765448370049), (-0.074848436068, 0.988829653553, -0.054750609422, 0.991804462414, -0.874492089886), (-0.207319304602, 0.969059761576, -0.187221477956, 0.971975094419, -2.990353956927), (0.21449785157, 1.032011561499, 0.234595678216, 1.035116279411, 3.747027970772), (0.203504589458, 1.030370932077, 0.223602416104, 1.033470714297, 3.57144050498), (0.182449318248, 1.027228653008, 0.202547144894, 1.030318981953, 3.235139807732), (0.28906850759, 1.043140452178, 0.309166334236, 1.0462786504, 4.938091403963), (0.238138687146, 1.035539709013, 0.258236513792, 1.038655041054, 4.124626027272), (0.304923514496, 1.045506646175, 0.325021341142, 1.048651962888, 5.191332021197), (-6.638028475366, 0.009343659095, -6.61793064872, 0.009371768688, -105.703444487869), (0.302894958494, 1.045203905403, 0.32299278514, 1.048348311346, 5.158931355778), (-6.680899475529, 0.002945610591, -6.660801648883, 0.002954472207, -106.388192126743), (-5.277679368932, 0.212361539047, -5.257581542286, 0.21300041045, -83.975567015498), (-0.508951244593, 0.924044348478, -0.488853417947, 0.926824256328, -7.808103902784), (-6.645502100348, 0.008228298712, -6.625404273702, 0.00825305284, -105.822815322258)], [(86.674731810364, 1.844986645807, 85.235781642666, 1.819462790653), (84.606549992182, 1.824824068076, 83.167599824484, 1.799579145408), (105.071742243639, 2.024337972477, 103.632792075941, 1.996332940944), (161.065836104842, 2.570220960155, 159.626885937144, 2.53466409168), (116.089876458517, 2.131753087342, 114.650926290819, 2.102262057067), (74.424731810364, 1.725562146938, 72.985781642666, 1.70169043036), (74.424731810364, 1.725562146938, 72.985781642666, 1.70169043036), (96.314328413336, 1.938962482021, 94.875378245638, 1.912138549364), (116.297198720966, 2.133774259366, 114.858248553268, 2.104255267858), (69.24632439307, 1.675078170549, 67.807374225372, 1.65190485778), (62.66816856454, 1.610948132728, 61.229218396842, 1.588662005674), (-78.854168893791, 0.231255542535, -80.293119061489, 0.228056314516), (-95.80186572915, 0.066033485264, -97.240815896848, 0.065119966938), (-102.263166278808, 0.003042662392, -103.702116446506, 0.003000569689)], [(1, 52, 0.353741496599, 0.110403397028, 0.353741496599, 0.110403397028, 0.146745066217, 0.146745066217, 9.0, 9, 9, 0.148288973384), (2, 32, 0.21768707483, 0.135881104034, 0.571428571429, 0.246284501062, 0.160269471174, 0.307014537391, 8.0, 8, 8, 0.162230671736), (3, 23, 0.156462585034, 0.146496815287, 0.727891156463, 0.392781316348, 0.159962944588, 0.466977481979, 7.0, 7, 7, 0.153041825095), (4, 12, 0.081632653061, 0.101910828025, 0.809523809524, 0.494692144374, 0.104947222561, 0.571924704541, 7.0, 7, 7, 0.106463878327), (5, 4, 0.027210884354, 0.042462845011, 0.836734693878, 0.537154989384, 0.041681769934, 0.613606474474, 6.5, 6, 7, 0.041191381496), (6, 8, 0.054421768707, 0.101910828025, 0.891156462585, 0.63906581741, 0.096023689329, 0.709630163803, 6.0, 6, 6, 0.091254752852), (7, 3, 0.020408163265, 0.044585987261, 0.91156462585, 0.683651804671, 0.040526114758, 0.750156278561, 6.0, 6, 6, 0.039923954373), (8, 4, 0.027210884354, 0.067940552017, 0.938775510204, 0.751592356688, 0.059794894494, 0.809951173055, 6.0, 6, 6, 0.060836501901), (9, 4, 0.027210884354, 0.076433121019, 0.965986394558, 0.828025477707, 0.065325117072, 0.875276290127, 6.0, 6, 6, 0.068441064639), (10, 0, 0.0, 0.0, 0.965986394558, 0.828025477707, 0.0, 0.875276290127, 0.0, 0, 0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293, 1.0, 1.0, 0.124723709873, 1.0, 5.0, 5, 5, 0.128326996198)], [('DT', 6, 0.012738853503, 6, '001010', 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.021035505324, 0.000937678678, 9, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, 0.021149678765, 0.001051852119, 9), ('INTEGRAL_CLAMP', 3, 0.006369426752, 7, '0111110', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('KD', 3, 0.006369426752, 7, '0111111', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('KI_PID', 3, 0.006369426752, 7, '1000000', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('KP', 3, 0.006369426752, 7, '1000001', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('Q_START', 4, 0.008492569002, 7, '1000010', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('Q_STEP', 5, 0.010615711253, 7, '1000011', 0.04825286817, 0.010420442483, 6.7, -0.000636942675, 0.999904942966, 6.680474081792, -6.5034237e-05, 0.019525918208, -0.000571908438, 9, 6.68669527897, -0.013941663705, 0.99791935247, 6.666460508509, -0.01407860752, 0.02023477046, 0.000136943814, 9), ('T_END', 3, 0.006369426752, 7, '1000100', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('_', 15, 0.031847133758, 5, '00000', 0.109770952004, 0.023705573059, 6.704255319149, 0.003618376474, 1.000540004854, 6.684071421262, 0.003532305233, 0.020183897887, 8.6071241e-05, 9, 6.714912280702, 0.014275338027, 1.002130444934, 6.690025040516, 0.009485924487, 0.024887240186, 0.00478941354, 9), ('abs', 3, 0.006369426752, 7, '1000101', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('ap', 4, 0.008492569002, 7, '1000110', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('args', 6, 0.012738853503, 6, '001011', 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.021035505324, 0.000937678678, 9, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, 0.021149678765, 0.001051852119, 9), ('ax', 3, 0.006369426752, 7, '1000111', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('axes', 9, 0.019108280255, 6, '001100', 0.075623570382, 0.016331279268, 6.702127659574, 0.001490716899, 1.00022247391, 6.682430857406, 0.001891741376, 0.019696802169, -0.000401024477, 9, 6.692640692641, -0.007996250034, 0.998806643293, 6.671618171492, -0.008920944537, 0.021022521149, 0.000924694503, 9), ('bench', 4, 0.008492569002, 7, '1001000', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('c', 3, 0.006369426752, 7, '1001001', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('col', 9, 0.019108280255, 6, '001101', 0.075623570382, 0.016331279268, 6.702127659574, 0.001490716899, 1.00022247391, 6.682430857406, 0.001891741376, 0.019696802169, -0.000401024477, 9, 6.692640692641, -0.007996250034, 0.998806643293, 6.671618171492, -0.008920944537, 0.021022521149, 0.000924694503, 9), ('ctl', 5, 0.010615711253, 7, '1001010', 0.04825286817, 0.010420442483, 6.7, -0.000636942675, 0.999904942966, 6.680474081792, -6.5034237e-05, 0.019525918208, -0.000571908438, 9, 6.68669527897, -0.013941663705, 0.99791935247, 6.666460508509, -0.01407860752, 0.02023477046, 0.000136943814, 9), ('default', 3, 0.006369426752, 7, '1001011', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('e', 7, 0.014861995754, 6, '001110', 0.062553366486, 0.013508704919, 6.702127659574, 0.001490716899, 1.00022247391, 6.681606143442, 0.001067027413, 0.020521516133, 0.000423689486, 9, 6.689655172414, -0.010981770261, 0.998361085617, 6.668113963956, -0.012425152073, 0.021541208458, 0.001443381812, 9), ('err', 3, 0.006369426752, 7, '1001100', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('f', 6, 0.012738853503, 6, '001111', 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.021035505324, 0.000937678678, 9, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, 0.021149678765, 0.001051852119, 9), ('fig', 4, 0.008492569002, 7, '1001101', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('float', 7, 0.014861995754, 6, '010000', 0.062553366486, 0.013508704919, 6.702127659574, 0.001490716899, 1.00022247391, 6.681606143442, 0.001067027413, 0.020521516133, 0.000423689486, 9, 6.689655172414, -0.010981770261, 0.998361085617, 6.668113963956, -0.012425152073, 0.021541208458, 0.001443381812, 9), ('gazebo', 3, 0.006369426752, 7, '1001110', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('inertia', 4, 0.008492569002, 7, '1001111', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('join', 3, 0.006369426752, 7, '1010000', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('k', 4, 0.008492569002, 7, '1010001', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('key', 3, 0.006369426752, 7, '1010010', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('ki', 8, 0.016985138004, 6, '010001', 0.069221512566, 0.014948723624, 6.702127659574, 0.001490716899, 1.00022247391, 6.682046156411, 0.001507040382, 0.020081503163, -1.6323483e-05, 9, 6.691144708423, -0.009492234252, 0.998583383291, 6.669663659895, -0.010875456134, 0.021481048528, 0.001383221882, 9), ('label', 4, 0.008492569002, 7, '1010011', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('len', 8, 0.016985138004, 6, '010010', 0.069221512566, 0.014948723624, 6.702127659574, 0.001490716899, 1.00022247391, 6.682046156411, 0.001507040382, 0.020081503163, -1.6323483e-05, 9, 6.691144708423, -0.009492234252, 0.998583383291, 6.669663659895, -0.010875456134, 0.021481048528, 0.001383221882, 9), ('math', 6, 0.012738853503, 6, '010011', 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.021035505324, 0.000937678678, 9, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, 0.021149678765, 0.001051852119, 9), ('max', 8, 0.016985138004, 6, '010100', 0.069221512566, 0.014948723624, 6.702127659574, 0.001490716899, 1.00022247391, 6.682046156411, 0.001507040382, 0.020081503163, -1.6323483e-05, 9, 6.691144708423, -0.009492234252, 0.998583383291, 6.669663659895, -0.010875456134, 0.021481048528, 0.001383221882, 9), ('name', 6, 0.012738853503, 6, '010101', 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.021035505324, 0.000937678678, 9, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, 0.021149678765, 0.001051852119, 9), ('open', 3, 0.006369426752, 7, '1010100', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('os', 5, 0.010615711253, 6, '010110', 0.04825286817, 0.010420442483, 6.7, -0.000636942675, 0.999904942966, 6.680474081792, -6.5034237e-05, 0.019525918208, -0.000571908438, 9, 6.68669527897, -0.013941663705, 0.99791935247, 6.666460508509, -0.01407860752, 0.02023477046, 0.000136943814, 9), ('out', 3, 0.006369426752, 7, '1010101', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('out_dir', 4, 0.008492569002, 7, '1010110', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('p', 12, 0.025477707006, 5, '00001', 0.093501947624, 0.020192202127, 6.704255319149, 0.003618376474, 1.000540004854, 6.683359532279, 0.00282041625, 0.02089578687, 0.000797960224, 9, 6.703703703704, 0.003066761029, 1.000457682017, 6.679539369755, -0.000999746274, 0.024164333948, 0.004066507302, 9), ('path', 9, 0.019108280255, 6, '010111', 0.075623570382, 0.016331279268, 6.702127659574, 0.001490716899, 1.00022247391, 6.682430857406, 0.001891741376, 0.019696802169, -0.000401024477, 9, 6.692640692641, -0.007996250034, 0.998806643293, 6.671618171492, -0.008920944537, 0.021022521149, 0.000924694503, 9), ('payload', 6, 0.012738853503, 6, '011000', 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.021035505324, 0.000937678678, 9, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, 0.021149678765, 0.001051852119, 9), ('payload_kg', 5, 0.010615711253, 6, '011001', 0.04825286817, 0.010420442483, 6.7, -0.000636942675, 0.999904942966, 6.680474081792, -6.5034237e-05, 0.019525918208, -0.000571908438, 9, 6.68669527897, -0.013941663705, 0.99791935247, 6.666460508509, -0.01407860752, 0.02023477046, 0.000136943814, 9), ('plant_coeffs', 3, 0.006369426752, 7, '1010111', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('q', 6, 0.012738853503, 6, '011010', 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.021035505324, 0.000937678678, 9, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, 0.021149678765, 0.001051852119, 9), ('qd', 6, 0.012738853503, 6, '011011', 0.055580874201, 0.012002961166, 6.702127659574, 0.001490716899, 1.00022247391, 6.68109215425, 0.000553038221, 0.021035505324, 0.000937678678, 9, 6.688172043011, -0.012464899664, 0.998139744061, 6.667022364246, -0.013516751783, 0.021149678765, 0.001051852119, 9), ('qdes', 3, 0.006369426752, 7, '1011000', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('qq', 4, 0.008492569002, 7, '1011001', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('r', 18, 0.03821656051, 5, '00010', 0.124757439597, 0.026941978229, 6.704255319149, 0.003618376474, 1.000540004854, 6.684648850409, 0.00410973438, 0.01960646874, -0.000491357906, 9, 6.726269315673, 0.025632372998, 1.003825363651, 6.70263625353, 0.022097137501, 0.023633062144, 0.003535235497, 9), ('rows', 18, 0.03821656051, 5, '00011', 0.124757439597, 0.026941978229, 6.704255319149, 0.003618376474, 1.000540004854, 6.684648850409, 0.00410973438, 0.01960646874, -0.000491357906, 9, 6.726269315673, 0.025632372998, 1.003825363651, 6.70263625353, 0.022097137501, 0.023633062144, 0.003535235497, 9), ('run_step', 3, 0.006369426752, 7, '1011010', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('series', 3, 0.006369426752, 7, '1011011', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('sqrt', 3, 0.006369426752, 7, '1011100', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('ss', 3, 0.006369426752, 7, '1011101', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('stats', 4, 0.008492569002, 7, '1011110', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('sum', 7, 0.014861995754, 6, '011100', 0.062553366486, 0.013508704919, 6.702127659574, 0.001490716899, 1.00022247391, 6.681606143442, 0.001067027413, 0.020521516133, 0.000423689486, 9, 6.689655172414, -0.010981770261, 0.998361085617, 6.668113963956, -0.012425152073, 0.021541208458, 0.001443381812, 9), ('t', 9, 0.019108280255, 6, '011101', 0.075623570382, 0.016331279268, 6.702127659574, 0.001490716899, 1.00022247391, 6.682430857406, 0.001891741376, 0.019696802169, -0.000401024477, 9, 6.692640692641, -0.007996250034, 0.998806643293, 6.671618171492, -0.008920944537, 0.021022521149, 0.000924694503, 9), ('tau', 8, 0.016985138004, 6, '011110', 0.069221512566, 0.014948723624, 6.702127659574, 0.001490716899, 1.00022247391, 6.682046156411, 0.001507040382, 0.020081503163, -1.6323483e-05, 9, 6.691144708423, -0.009492234252, 0.998583383291, 6.669663659895, -0.010875456134, 0.021481048528, 0.001383221882, 9), ('taus', 4, 0.008492569002, 7, '1011111', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('tip', 3, 0.006369426752, 7, '1100000', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('track', 4, 0.008492569002, 7, '1100001', 0.040497356543, 0.00874560188, 6.7, -0.000636942675, 0.999904942966, 6.679698490352, -0.000840625677, 0.020301509648, 0.000203683002, 9, 6.687366167024, -0.013270775652, 0.998019475497, 6.66652973132, -0.014009384709, 0.020836435703, 0.000738609057, 9), ('w', 3, 0.006369426752, 7, '1100010', 0.032205387295, 0.006954910634, 6.7, -0.000636942675, 0.999904942966, 6.678655458446, -0.001883657583, 0.021344541554, 0.001246714908, 9, 6.688034188034, -0.012602754641, 0.998119170648, 6.667384165276, -0.013154950753, 0.020650022758, 0.000552196112, 9), ('x', 18, 0.03821656051, 5, '00100', 0.124757439597, 0.026941978229, 6.704255319149, 0.003618376474, 1.000540004854, 6.684648850409, 0.00410973438, 0.01960646874, -0.000491357906, 9, 6.726269315673, 0.025632372998, 1.003825363651, 6.70263625353, 0.022097137501, 0.023633062144, 0.003535235497, 9)], (63, (-0.009734262644, -0.012602754641, -0.013941663705, 0.025632372998), (0.000342456177, -0.000636942675, -0.000636942675, 0.003618376474)), ((50, 8, 0, 0, 1, 4), (['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'abs', 'ap', 'args', 'ax', 'bench', 'c', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'label', 'math', 'name', 'open', 'os', 'out', 'out_dir', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 'taus', 'tip', 'track', 'w'], ['axes', 'col', 'ki', 'len', 'max', 'path', 't', 'tau'], [], [], ['p'], ['_', 'r', 'rows', 'x']), [('r', 18, 0.025632372998, 0.003618376474), ('rows', 18, 0.025632372998, 0.003618376474), ('x', 18, 0.025632372998, 0.003618376474), ('_', 15, 0.014275338027, 0.003618376474), ('p', 12, 0.003066761029, 0.003618376474), ('axes', 9, -0.007996250034, 0.001490716899), ('col', 9, -0.007996250034, 0.001490716899), ('path', 9, -0.007996250034, 0.001490716899), ('t', 9, -0.007996250034, 0.001490716899), ('ki', 8, -0.009492234252, 0.001490716899)], [('INTEGRAL_CLAMP', 3, -0.012602754641, -0.000636942675), ('KD', 3, -0.012602754641, -0.000636942675), ('KI_PID', 3, -0.012602754641, -0.000636942675), ('KP', 3, -0.012602754641, -0.000636942675), ('T_END', 3, -0.012602754641, -0.000636942675), ('abs', 3, -0.012602754641, -0.000636942675), ('ax', 3, -0.012602754641, -0.000636942675), ('c', 3, -0.012602754641, -0.000636942675), ('default', 3, -0.012602754641, -0.000636942675), ('err', 3, -0.012602754641, -0.000636942675)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-huffman inventory")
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
