from paircalc import *
from scipy.optimize import brentq
from scipy.stats import beta, norm,binom
from scipy.integrate import quad
import pandas as pd
# Validate upper limits against a second likelihood formulation. Verify the two-sided
# 97.5 percent Wilks cutoff using the normal quantile, independent of chi2 code.
def upper(n,i):
 if i==n:return 1.
 c=norm.ppf(1-.05/4)**2/2
 if i==0:return -np.expm1(-c/n)
 def f(z):return i*np.log(i/(n*z))+(n-i)*np.log((n-i)/(n*(1-z)))-c
 return brentq(f,i/n,1-1e-14,xtol=3e-15)
def lr_ep(a,b):
 if a+b>=1:return 0.
 if max(a,b)<=.5:return -np.log(4*a*b)
 return np.log((1-max(a,b))/min(a,b))
def low(a,e):
 if a<np.exp(-e)*.5:return 1-np.exp(e)*a
 if a<.5:return np.exp(-e)/(4*a)
 return np.exp(-e)*(1-a)
def actual(n,i,j,z):
 def f(a):
  return beta.pdf(a,i+.5,n-i+.5)*(betainc(j+.5,n-j+.5,1-low(1-a,z))-betainc(j+.5,n-j+.5,low(a,z)))
 po=.5*np.exp(-z)
 return sum(quad(f,l,r,epsabs=2e-10)[0] for l,r in zip([0,po,.5,1-po],[po,.5,1-po,1]))
for n in [1,3,8,114,115,244]:
 u=bounds(n)
 v=np.array([upper(n,i) for i in range(n+1)])
 assert np.max(abs(u-v))<1e-10
 for i in range(n+1):
  x=u[i]<boundary(u,.5)
  y=[lr_ep(v[i],vj)>.5 for vj in v]
  assert np.array_equal(x,y)
 if n<=115:
  post=jc(n,.5)
  assert np.array_equal(post<.025,jc(n,.5,164)<.025)
  todo=list(np.ndindex(post.shape)) if n<=3 else [np.unravel_index(abs(post-.025).argmin(),post.shape),(int(.34*n),int(.37*n))]
  for i,j in todo:
   err=abs(actual(n,i,j,.5)-post[i,j])
   assert err<5e-8,(n,i,j,err)
  if n==3:
   print('6-call posterior mass and rejection')
   print(post.round(7));assert np.sum(post<.025)==2
   assert post[0,0]<.025 and post[n,n]<.025
   assert not np.any(u[:,None]<boundary(u,.5))
 print('validated n=',n,flush=True)
t=pd.read_csv('tables/L.csv');s=pd.read_csv('tables/summary.csv');c=pd.read_csv('tables/curve.csv');p=pd.read_csv('tables/pair-small.csv')
for name,den in zip(task,D):
 # Independent probabilities at six calls and independent cross-check for every two-call budget.
 for mode,e in [('power',1.),('control',.5)]:
  error=ph(e,den)
  prob=(1-error)**6+error**6
  assert abs(c[(c.score=='BayE')&(c.calls==6)&(c['mode']==mode)][name].iloc[0]-prob)<1e-12
  for n in range(1,9):
   for method in ['LR','BayE','CP']:
    r=p[(p.method==method)&(p.B==n*2)&(p.task==name)&(p['mode']==mode)].rate.iloc[0]
    ex=c[(c.score==method)&(c.calls==n*2)&(c['mode']==mode)][name].iloc[0]
    assert abs(r-ex)<5*np.sqrt(ex*(1-ex)/8192)+.0001
 h=np.load('tables/exact-'+name+'.npz')
 for i,b in enumerate(h['calls'][:120]):
  a=h['h'][i];r=h['rho'][i]
  assert abs(binom.cdf(a-1,b,ph(.5,den))+binom.pmf(a,b,ph(.5,den))*r-.05)<1e-12
 # Grid-based one-sided endpoints, with conditional decisions. Cross-check from raw sufficient statistics.
 grid=np.arange(1,56)/50.
 z=np.load('tables/dp-'+name+'-power.npz')
 for b in [2,6,16]:
  t0=t[(t.task==name)&(t.B==b)].iloc[0]
  pt=ph(grid,den)
  hits=(z['fn'][:,b//2-1]+z['fp'][:,b//2-1]).astype(int)
  thresh=binom.ppf(.05,b,pt)
  rho=(.05-binom.cdf(thresh-1,b,pt))/binom.pmf(thresh,b,pt)
  reject=(hits[:,None]<thresh)+(hits[:,None]==thresh)*rho
  test=.02*np.minimum.accumulate(reject,axis=1).sum(1).mean()
  assert abs(test-t0['D-Pair'])<1e-12
  r=np.ones(1024);val=0
  for k in range(1,56):
   r=np.minimum(r,np.load('tables/level-'+name+'-%02d.npy'%k)[:,b-1])
   val+=.02*r.mean()
  assert abs(val-t0['PrivGauge'])<1e-12
  print(name,b,'%.3f %.3f'%(test,val))
print('OK')
