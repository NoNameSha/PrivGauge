from native_service import *
import pandas as pd
from scipy.stats import binom
def gets(prefix,k):return pd.read_csv(prefix+'-'+k+'.csv')
def pull(d,m):
 z=d[d.method==m];z1=z[z.arm==1];z2=z[z.arm==2]
 assert len(z1)==len(z2)>0
 assert (z['rate'].between(0,1)).all() and z1.B.tolist()==z2.B.tolist()
 def bo(r,v='rate',ev=True):
  w=r[(r[v]>=.8)&((r.B%2==0) if ev else (r.B>0))]
  return int(w.B.min()) if len(w) else None
 def at(b,u,name='rate'):return float(u[u.B==b][name].iloc[0])
 b=bo(z1);allb=bo(z1,ev=False)
 rec=dict(p6=at(6,z1),fp6=at(6,z2),se6=at(6,z1,'SE'),se6f=at(6,z2,'SE'),B80_even=b,B80_any=allb,
          p16=at(16,z1),FP16=at(16,z2),prev=at(b-2,z1) if b and b>=4 else 0,current=at(b,z1) if b else 0)
 if 'exact' in z:
  rec.update(exact6=at(6,z1,'exact'),exactFP=at(6,z2,'exact'),exact80=bo(z1,'exact'))
 return rec
def check(k):
 z=gets('main-dpa',k);l=gets('main-bounds',k)
 out=[]
 for m in ['BayE','LR','Pair']:
  r=pull(z,m);s=l[(l.arm==1)&(l.method==m)].sort_values('B')
  assert list(s.B)==[2,6,16]
  out.append(dict(task=k,design='pair',method=m,**r,**{'L'+str(b):a for b,a in zip(s.B,s.L)},seL6=s.SE.iloc[1],over6=s.above.iloc[1]))
 for tag in ['main','main3'] if 'distinct' in k else ['main']:
  if not Path(tag+'-endpoints-'+k+'.csv').exists():continue
  z=gets(tag+'-power',k);l=gets(tag+'-endpoints',k)
  if len(z.arm.unique())<2:continue
  for m in z.method.unique():
   r=pull(z,m);s=l[l.method==m].sort_values('B')
   assert list(s.B)==[2,6,16]
   out.append(dict(task=k,design='k'+str(z.k.iloc[0]),method=m,**r,**{'L'+str(b):a for b,a in zip(s.B,s.L)},seL6=s.SE.iloc[1],over6=s.above.iloc[1]))
 return out
def report():
 x=pd.DataFrame(sum([check(k) for k in tasks],[]))
 for col in ['p6','fp6','p16','se6','se6f','exact6','exactFP','over6']:x[col]*=100
 x['p6']=x.p6.round(2);x['fp6']=x.fp6.round(2)
 y=x.iloc[:, :][['task','design','method','p6','fp6','B80_even','B80_any','L2','L6','L16','over6','seL6']]
 print(y.round(4).to_string(index=False))
 print('model',x[(x.design=='pair')&x.task.isin(['retail_count','retail_sum'])][['task','method','exact6','exactFP','exact80']].round(4).to_string(index=False))
 print('done rows',len(x))
 if 'final' in sys.argv:
  assert len(x)==41,len(x)
  assert x.over6.between(0.,100.).all()
  assert x[['L2','L6','L16']].apply(lambda c: c.between(0.,1.1+1e-10)).all().all()
  print('selected by pilots')
  for k in tasks:
   p=gets('pilot',k)
   for k1,v in p.groupby('method'):
    a=v.sort_values(['B80','power6','power16','k'],ascending=[True,False,False,True]).iloc[0]
    print(k,k1,int(a.k),int(a.B80))
  print('6 call power and bound gains; vs BayE, then Adaptive on same input')
  for k in tasks:
   y=x[x.task==k]
   for r in y[y.method.isin(['WN','Nested'])].itertuples():
    m=y[y.method=='BayE'].iloc[0];comp=y[(y.method=='Adaptive')&(y.design==r.design)].iloc[0]
    print(k,r.design,r.method,round(r.p6-m.p6,2),round(r.L6-m.L6,4),round(r.p6-comp.p6,2),round(r.L6-comp.L6,4))
  print('rate/SE/coverage checks')
  print(x[x.design.str.startswith('k')][['task','design','method','se6','se6f','prev','current','p16','over6']].round(4).to_string(index=False))
  x.to_csv('results.csv',index=False)
if __name__=='__main__':report()
