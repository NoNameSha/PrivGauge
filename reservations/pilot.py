"""Simulate the two planning objectives without using service reports."""
import json
import math
import sys
import time
import numpy as np
from multi import Design, G, score, seed, status, tasks
from scipy.special import rel_entr
import multiprocessing as mp
names=['PrivGauge','Adaptive']
NI=1024
NE=8192
LEVELS=range(2,111,2)
tag='pg137-complete-1-'
def rng0(*a):
 return np.random.default_rng(seed(tag+'-'.join(map(str,a))))
def menu(key):
 return [1,2,3,6] if key.endswith('distinct') else [1,2,4,6,8,12]
def xdata(key,k,rng,n,B):
 x=rng.integers(0,2,(n,B,G,k),dtype=np.uint8)
 return x,x@(1<<(np.arange(k)*(2 if key.endswith('distinct') and k<6 else 1)))
def which(key,k):return key.endswith('distinct') and k==6
def lcb(p,n,M,xi=.05):
 lo,hi=0.,p
 for _ in range(60):
  t=(lo+hi)/2
  if n*(rel_entr(p,t)+rel_entr(1-p,1-t))>math.log(M/xi):lo=t
  else:hi=t
 return lo
def pilot(k):
 name=q.name
 def gen(mode,b):
  rng=rng0(name,mode,k)
  x,ms=xdata(name,k,rng,NI,b)
  mu=q.tab[ms,np.arange(G)]-q.base; p=-np.expm1(-1/q.d)
  y=mu+rng.geometric(p,mu.shape)-rng.geometric(p,mu.shape)
  return x,y
 x,y=gen('pilot-d',16)
 pair=which(name,k)
 r=score(q,x,y,50,tag+'pilot-d'+str(k),pair)[:,:,[0,-1]].mean(0)
 x,y=gen('pilot-e',6)
 z=np.ones((NI,2));a=np.zeros_like(z)
 for h in LEVELS:
  rr=score(q,x,y,h,tag+'pilot-e'+str(k),pair)[:,-1][:,[0,-1]]
  z=np.minimum(z,rr);a+=.02*z
 out=[]
 for j,nm in enumerate(names):
  D=r[:,j].tolist()
  out.append(dict(name=nm,k=k,pwr=D,eps=a[:,j].mean()))
 return out
if __name__=='__main__':
 t0=time.time();key=sys.argv[1]
 q=Design(key);q.db.close()
 K=menu(key)
 M=2*16*len(K)
 with mp.get_context('fork').Pool(3) as pool:
  plans=sum(pool.map(pilot,K),[])
 out=dict(key=key,N=NI,mult=M,plans=plans)
 for nm in names:
  a=[v for v in plans if v['name']==nm]
  def choose(m):
   allrows=[(B,v['k'],p,lcb(p,NI,m)) for v in a for B,p in enumerate(v['pwr'],1)]
   return min((z for z in allrows if z[-1]>=.8),default=None)
  e=max(a,key=lambda v:(v['eps'],-v['k']))
  out[nm]=dict(selected=choose(M),global_kl=choose(2*16*sum(len(menu(k))for k in tasks)),estimate=[e['k'],e['eps']])
  status(key,nm,out[nm])
 # the full menu, seed tag and locked decisions are written before any service calls
 with open('lock-'+key+'.json','x')as f:json.dump(out,f)
 status(key,'locked',time.time()-t0)
