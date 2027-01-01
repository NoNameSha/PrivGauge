import numpy as np,math
from scipy.special import expit,bdtr,gammaln
from scipy.stats import binom
from math import comb
from functools import lru_cache
# PAABT's critical error quantile for a fixed pure-DP claim.
def v_sophiscated(n,p_min_e,gamma):
 return p_min_e - binom.ppf(1-gamma,n,p_min_e)/n
from fdp import reject_fd
# Number of hits required, strict cutoff. Rejecting endpoints include ccrit.
def fdcrit(r,p):
 r,p=np.broadcast_arrays(r,p)
 a=np.floor(r*p).astype(int); b=r+np.ones_like(a)
 for j in range(1+int(np.log2(r.max()+1))):
  c=np.maximum(1,(a+b)//2)
  # In the pure-eta special case Appendix B unfolds as a binomial tail ratio.
  t=(c-r*p)*binom.cdf(c-1,r,p)>19.*c*(1.-p)*binom.pmf(c,r,p)
  active=b-a>1
  b=np.where(active&t,c,b);a=np.where(active&(~t),c,a)
 assert (b-a==1).all()
 return b
def cutoff(r,eta):
 p=expit(eta);q=expit(-eta)
 r=np.asarray(r)
 a=r-np.rint(r*(q-v_sophiscated(r,q,.95))).astype(int)+1
 assert (binom.sf(a-1,r,p)<.05+1.e-12).all() and (binom.sf(a-2,r,p)>=.05-1.e-12).all()
 b=fdcrit(r,p)
 assert np.all(b>=a)
 return np.stack((a,b),axis=-1).astype('i2')
def thresholds(rmax):
 global cuts,gr,inv
 cuts=cutoff(np.arange(1,rmax+1),.5)
 gr=cutoff(np.arange(1,577)[None,:],np.arange(2,111,2)[:,None]/100.)
 assert np.all(gr[1:]>=gr[:-1]) and np.all(gr[24]==cuts[:576])
 inv=np.zeros((2,576,578),dtype='i2')
 for m in range(2):
  i=np.broadcast_to(np.arange(576),gr[:,:,m].shape)
  np.add.at(inv[m],(i,gr[:,:,m]),1)
 inv=inv.cumsum(2,dtype=np.int16)
# Full likelihood at each possible report, moments for pre-reveal MAP membership decoding.
@lru_cache(maxsize=None)
def posterior(op,d,k):
 ys=np.arange(-1,k*d+1)
 if op=='distinct' and k==6:
  t=np.arange(4)
  prior=binom.pmf(t,3,.75)
  means=t*(2./9)
 else:
  t=np.arange(k+1)
  prior=binom.pmf(t,k,.5)
  means=t/k
 L=np.exp(-np.abs(ys[:,None]/d-t))
 if op=='having':
  z=np.exp(-1)
  L[0]=np.where(t>=6,z**(t-5)/(1+z),1-z**(6-t)/(1+z))
 a=L*prior
 return np.round((a@means)/a.sum(axis=1),13)
def predict(op,d,k,y,gen):
 if op=='having': ix=np.where(y<6,-1,np.minimum(k,y))
 else:ix=y.clip(0,k*d)
 p=posterior(op,d,k)[ix+1]
 conf=np.abs(p-.5)
 hats=np.broadcast_to((p>.5)[...,None],(*y.shape,k)).copy()
 at=p==.5
 if np.any(at):hats[at]=gen.integers(0,2,size=(int(at.sum()),k))
 return hats,conf
def hits(x,guesses,conf,u,B,limit=None):
 # The permutation depends only on the confidence values and independent tie coins.
 k=x.shape[3]
 n=x.shape[0];m=B*x.shape[2]*k
 order=np.argsort(-np.broadcast_to(conf[:,:B,:,None],x[:,:B].shape).reshape(n,m)+u[:,:B].reshape(n,m)*1e-14,axis=1)
 ok=(guesses[:,:B]==x[:,:B]).reshape(n,m)
 return np.take_along_axis(ok,order if limit is None else order[:,:limit],axis=1).cumsum(axis=1,dtype=np.int16)
def ratevec(a):
 # columns are the fixed top r budgets
 return np.stack([(a>=cuts[None,:a.shape[1],j]).mean(axis=0) for j in range(2)])
def lvec(a):
 idx=np.arange(a.shape[1])
 return .02*np.stack([inv[j,idx,a].mean(axis=0) for j in range(2)])

