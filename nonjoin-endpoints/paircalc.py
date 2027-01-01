"""DPAudit's Laplace estimators from Xu et al. (TIFS 2026, Fig. 4 and Eqs. 12–14)."""
import numpy as np
from scipy.special import xlogy, xlog1py, betainc, betaln, roots_legendre
from scipy.stats import chi2


def boundary(x,e):
 # Laplace ROC lower edge of the non-rejection region for the other error
 r=.5*np.exp(-e)
 return np.where(x<=r,1-np.exp(e)*x,np.where(x<=.5,.5*r/np.maximum(x,1e-300),2*r*(1-x)))
def bounds(n):
 # Solve the same 2*log LR cutoff in Fig. 4 (two 97.5% intervals for 95% nominal joint confidence). Treat 0 log 0 by its limit.
 x=np.arange(n+1);p=x/n;left=p.copy();right=np.ones_like(p);crit=chi2.ppf(.975,1)/2
 c=xlogy(x,p)+xlog1py(n-x,-p)
 with np.errstate(all="ignore"):
  for _ in range(48):
   q=(left+right)/2
   mask=(c-xlogy(x,q)-xlog1py(n-x,-q))<=crit
   left=np.where(mask,q,left);right=np.where(mask,right,q)
 u=(left+right)*.5;u[-1]=1.
 return u
def jc(n,e,q=None):
 # Integral for the posterior lower quantile used by BayE. Both posteriors are independent Jeffreys beta.
 # Integrate out one beta variable analytically. t transform handles the square-root singularities.
 r=.5*np.exp(-e)
 z,w=roots_legendre(q or max(32,int(4*np.sqrt(n))))
 nodes=[];weights=[]
 edges=np.arcsin(np.sqrt([0,r,.5,1.]))
 for a,b in zip(edges[:-1],edges[1:]):
  nodes.append(a+(b-a)*.5*(1+z));weights.append(w*(b-a)*.5)
 x=np.sin(np.concatenate(nodes))**2
 counts=np.arange(n+1)[:,None]
 mass=np.exp(counts*np.log(x)+(n-counts)*np.log1p(-x)-betaln(counts+.5,n-counts+.5))*(2*np.concatenate(weights))
 assert abs(mass.sum(axis=1)-1).max()<3e-7
 cdf=betainc(counts+.5,n-counts+.5,boundary(x,e))
 u=mass@cdf.T
 # symmetric formula for comparison on the lower ROC edge
 prob=1-u-u[::-1,::-1]
 assert abs(prob-prob.T).max()<1e-6,(n,abs(prob-prob.T).max())
 assert prob.min()>-1e-6 and prob.max()<1+1e-6
 return np.clip(prob,0,1)
