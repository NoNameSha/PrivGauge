"""Re-run detection planning under 24 independent pilot draws per task."""
import math
import sys
import numpy as np
from multi import Design, G, seed, score
import scipy.special as sp
import scipy.optimize as so
from collections import Counter
def rep(key):
 q=Design(key);q.db.close()
 R=24;n=1024
 keys=[1,2,3,6] if q.op=='distinct' else [1,2,4,6,8,12]
 bound=so.brentq(lambda t: n*(sp.rel_entr(t,.8)+sp.rel_entr(1-t,.2))-math.log(32*len(keys)/.05),.8,.99)
 best=np.full((R,2,2),100)
 for k in keys:
  pa=q.op=='distinct'
  tag='repeat-pilot-'+key+'-'+str(k)
  rng=np.random.default_rng(seed(tag))
  for i in range(0,R,4):
   x=rng.integers(0,2,(4*n,16,G,k),dtype=np.uint8)
   mu=q.tab[x@(1<<(np.arange(k)*(2 if pa and k<6 else 1))),np.arange(G)]-q.base
   p=-np.expm1(-1/q.d)
   y=mu+rng.geometric(p,mu.shape)-rng.geometric(p,mu.shape)
   r=score(q,x,y,50,tag+'-'+str(i),pa and k==6)[:,:,[0,-1]].reshape(4,n,16,2).mean(1)
   for l in range(4):
    for j in range(2):
     b=np.flatnonzero(r[l,:,j]>=bound)
     if len(b) and b[0]+1<best[i+l,j,0]:best[i+l,j]=[b[0]+1,k]
 print('plans',key,bound,Counter(map(tuple,best.reshape(R,4))),flush=True)
 np.savetxt('reps-'+key+'.txt',best.reshape(R,4),fmt='%d')
if __name__=='__main__':rep(sys.argv[1])
