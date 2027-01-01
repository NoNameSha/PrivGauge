"""DPAudit for paired Laplace observations per Xu et al., TIFS 2026, Fig. 4 and Eqs 12-14. No new releases."""
import numpy as np, sys, time, json, os, csv
from scipy.special import xlogy, xlog1py, betainc, betaln, roots_legendre
from scipy.stats import chi2,binom
from pathlib import Path
plans=json.load(open('tables/design.json'))
task=list(plans)
D=np.array([plans[k]['D'] for k in task])
def ph(e,d):return np.exp(-e/2)*.5/np.cosh(e/(2*d))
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
 u=(left+right)*.5;u[-1]=1.;lo=1-u[::-1]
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
def small():
 eps=np.arange(1,56)/50
 res=[]
 for n in range(1,9):
  b=2*n;t=bounds(n)
  bay=np.stack([jc(n,e) for e in eps])
  for key,den in zip(task,D):
   for name,e0 in [('control',.5),('power',1.)]:
    dat=np.load('tables/dp-'+key+'-'+name+'.npz')
    x,y=dat['fn'][:,n-1],dat['fp'][:,n-1]
    # BayE as a mechanism-specific lower posterior endpoint; LR and BayE use Eq. (12) in the continuous Laplace family.
    hb=bay[:,x,y]<.025
    hl=t[x][None,:]<boundary(t[y][None,:],eps[:,None])
    he=binom.cdf(x+y,b,ph(eps[:,None],den))<=.05
    for method,v in [('BayE',hb),('LR',hl),('CP',he)]:
     l=np.logical_and.accumulate(v,axis=0).sum(0)*.02
     r=dict(task=key,mode=name,method=method,B=b,rate=v[24].mean(),mean=l.mean(),over=(l>e0).mean(),n=len(x),endpoint=((x==0)|(y==0)|(x==n)|(y==n)).mean(),weak=((t[x]>=1)|(t[y]>=1)).mean())
     res.append(r)
     if b==6 or b==16:print(key,b,name,method,'rate',round(r['rate'],5),'mean',round(r['mean'],5),'over',round(r['over'],5),flush=True)
 with open("tables/pair-small.csv","w") as f:
  w=csv.DictWriter(f,fieldnames=res[0]);w.writeheader();w.writerows(res)
def curve():
 out=[];done=set();T=time.time()
 for n in range(1,1601):
  k=np.arange(n+1)
  u=bounds(n)
  lim=boundary(u,.5)
  # Direct upper limits; use the ordered CDF.
  ix=u.argsort()
  count=np.searchsorted(u[ix],lim,side="left")
  B=2*n
  threshold=binom.ppf(.05,B,ph(.5,D)).astype(int)
  threshold-=binom.cdf(threshold,B,ph(.5,D))>.05
  if 'BayE' not in done:
   post=jc(n,.5)
   rejection=post<.025
  for mode,e in [('control',.5),('power',1.)]:
   ps=ph(e,D)
   p=binom.pmf(k[:,None],n,ps[None,:]);assert np.allclose(p.sum(0),1)
   lr=np.sum(p*np.vstack((np.zeros((1,3)),np.cumsum(p[ix],axis=0)))[count],0)
   cp=binom.cdf(threshold,B,ps)
   rates=dict(LR=lr,CP=cp)
   if 'BayE' not in done:rates['BayE']=np.sum(p*(rejection@p),axis=0)
   for m,r in rates.items():
    if m in done: continue
    out.append([m,B,mode,*r])
    if mode=='power' and r.min()>=.8:
     print(m,B,'power',r,'time',round(time.time()-T,2),flush=True)
     done.add(m)
  if len(done)==3 and B>=32:break
 with open('tables/curve.csv','w') as f:
  w=csv.writer(f);w.writerow(['score','calls','mode',*task]);w.writerows(out)
 assert len(done)==3
if __name__=='__main__':
 if sys.argv[1]=='short':small()
 else:curve()
