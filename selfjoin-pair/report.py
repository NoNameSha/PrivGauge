from paircalc import *
import pandas as pd
from scipy.stats import t
data=pd.read_csv('tables/pair-small.csv')
c=pd.read_csv('tables/curve.csv')
budgets=[2,4,6,8,10,12,14,16]
out=[];L=[]
for idx,(key,den) in enumerate(zip(task,D)):
 print(key)
 for name in ['power','control']:
  r=np.load('tables/ja-'+key+'-'+name+'.npz')['r']
  b=r.mean(0)
  print(name,'PrivGauge',np.round(b[[1,3,5,7,9,10,11,15]]*100,3),flush=True)
  if name=='power':
   print('B80',np.argmax(b>=.8)+1,2*(np.argmax(b[1::2]>=.8)+1))
  for z in budgets:
   v=r[:,z-1];out.append((key,name,z,'PrivGauge',v.mean(),v.std(ddof=1)/len(v)**.5))
  # exact size-randomized control for the public paired error statistic under the specifed noise family
  dat=np.load('tables/dp-'+key+'-'+name+'.npz')
  f=dat['fn']+dat['fp']
  q0=ph(.5,den)
  for z in budgets:
   er=f[:,z//2-1];u=int(binom.ppf(.05,z,q0));rho=(.05-binom.cdf(u-1,z,q0))/binom.pmf(u,z,q0)
   v=(er<u)+rho*(er==u)
   out.append((key,name,z,'DPA-pair-R',v.mean(),v.std(ddof=1)/len(v)**.5))
  if name=='power':
   eps=np.arange(1,56)/50
   v=binom.cdf(f[None,:,:]-1,np.array(budgets),ph(eps[:,None,None],den))
   mass=binom.pmf(f[None,:,:],np.array(budgets),ph(eps[:,None,None],den))
   u=np.clip((.05-v)/mass,0,1)
   l=np.minimum.accumulate(u,axis=0).sum(axis=0)*.02
   np.save('tables/lower-pair-'+key,l)
   print('paired model-based randomized E[L]',l.mean(0).round(4))
 if len(list(Path('tables').glob('level-'+key+'-*')))==55:
  z=np.array([np.load('tables/level-'+key+'-%02d.npy'%h) for h in range(1,56)])
  assert np.allclose(z[24],np.load('tables/ja-'+key+'-power.npz')['r'][:1024])
  lj=np.minimum.accumulate(z,axis=0).sum(axis=0)*.02
  np.save('tables/lower-privgauge-'+key,lj)
  print('PrivGauge lower',lj.mean(0)[1::2].round(4),'over',np.minimum.accumulate(z,axis=0)[50].mean(0)[1::2].round(4))
  for j,b in enumerate(budgets):
   a=lj[:,b-1];d=l[:,j]
   diff=a.mean()-d.mean()
   se=(a.var(ddof=1)/len(a)+d.var(ddof=1)/len(d))**.5
   L.append((key,b,a.mean(),d.mean(),diff,se,diff-3.11*se,diff+3.11*se))
 else:print('WAIT',key)
 for m in ['LR','BayE','CP']:
  h=c[(c.score==m)&(c['mode']=='power') & (c[key]>=.8)].calls.min()
  p=data[(data.task==key)&(data.method==m)&(data.B==6)].sort_values('mode')
  print(m,h,np.round(p[['rate','mean','endpoint','weak']].values,5))
 ts=np.arange(2,1002,2)
 q=ph(.5,den);qq=ph(1,den)
 h=binom.ppf(.05,ts,q)
 rho=(.05-binom.cdf(h-1,ts,q))/binom.pmf(h,ts,q)
 R=binom.cdf(h-1,ts,qq)+rho*binom.pmf(h,ts,qq)
 i=(R>=.8).argmax()
 print('paired randomized test',ts[i],R[i],R[i-1],R[2],R[7])
 np.savez('tables/exact-'+key+'.npz',calls=ts,power=R,rho=rho,h=h)
pd.DataFrame(out,columns=['task','mode','B','method','rate','se']).to_csv('tables/summary.csv',index=False)
pd.DataFrame(L,columns=['task','B','PrivGauge','D-Pair','gap','se','lo','hi']).to_csv('tables/L.csv',index=False)
print('done',len(L))
