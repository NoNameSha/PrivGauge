from paircalc import *
import pandas as pd
def loadfrom(k,mode):
 v=np.load('tables/extended-'+k+'-'+mode+'.npz')
 a,b=v['fn'],v['fp']
 assert a.shape==b.shape==(8192,272)
 assert np.max(np.diff(a))<=1 and np.max(np.diff(b))<=1
 return a,b
allx={(k,m):loadfrom(k,m) for k in task for m in ('power','control')}
out=[]
for n in range(1,273):
 u=bounds(n)
 if n<=153:bay=jc(n,.5)
 for (k,m),(x,y) in allx.items():
  i=x[:,n-1];j=y[:,n-1]
  out.append((k,m,2*n,'LR',(u[i]<boundary(u[j],.5)).mean()))
  if n<=153:
   out.append((k,m,2*n,'BayE',(bay[i,j]<.025).mean()))
   p=ph(.5,plans[k]['D']);h=binom.ppf(.05,2*n,p);r=(.05-binom.cdf(h-1,2*n,p))/binom.pmf(h,2*n,p)
   out.append((k,m,2*n,'Pair-R',((i+j<h)+r*(i+j==h)).mean()))
d=pd.DataFrame(out,columns=['task','mode','B','method','rate'])
s=pd.read_csv('tables/summary.csv')
q=s[s.method=='PrivGauge'][['task','mode','B','method','rate']]
d=pd.concat([d,q],ignore_index=True)
d.to_csv('tables/main-curves.csv',index=False)
c=pd.read_csv("tables/curve.csv")
for z in d[(d.method=='LR') | (d.method=='BayE')].itertuples():
 a=c[(c.score==z.method)&(c.calls==z.B)&(c['mode']==z.mode)]
 if len(a):
  p=a[z.task].iloc[0]
  assert abs(z.rate-p)<.001+5*np.sqrt(p*(1-p)/8192)
f=d[(d['mode']=='power') & (d.rate>=.8)].groupby(['task','method']).B.min()
assert len(f)==12
table=[]
for (k,m),n in f.items():
 z=d[(d.method==m)&(d.task==k)]
 u=z[z.B==6]
 v=u[u['mode']=='power'].rate.iloc[0];t=u[u['mode']=='control'].rate.iloc[0]
 print(k,m,'%.2f %.2f'%(100*v,100*t),n,'prev/current',z[(z['mode']=='power') & z.B.isin([n-2,n])].rate.round(5).to_list())
 table.append((k,m,n,v,t))
pd.DataFrame(table,columns=['task','method','B80','power6','control6']).to_csv('tables/main.csv',index=False)
print('OK')
