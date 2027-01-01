"""Paired inversion and simultaneous uncertainty on seventeen fixed plans at seven budgets."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
import sys,os,hashlib,json
from plansjoin import TASKS
N=1024
BS=[1,2,4,6,8,12,16]
FAMILY=7*(3*2+14*3)
Z=t.ppf(1-.05/(2*FAMILY),N-1)
D=Path('tables')
groups=['COUNT']*3+['SUM-D']*2+['SUM-S2','SUM-S3']+['Filtered COUNT']*2
ds=['Retail','Beijing','Clickstream','Retail','Chicago','Retail','Retail','Retail','Beijing']
groups+=['SUM-D','SUM-S3','SUM-S2','SUM-D','SUM-S3','SUM-S2','Filtered COUNT','Filtered COUNT']
ds+=['Beijing']*3+['Clickstream']*3+['Chicago','Clickstream']
assert len(groups)==len(ds)==len(TASKS)==17
def data(name,partial=False):
 methods=['Nested','OneInterval','Adaptive'] if '_' in name else ['WN','Totals','Nested','Adaptive']
 shapes=(N,len(BS),len(methods))
 a=[]
 for h in range(2,111,2):
  path=Path(f'outputs/first_{name}_{h:03d}.npz')
  if not path.exists():
   if partial:break
   raise ValueError(f'not ready {path}')
  with np.load(path,allow_pickle=False) as f:
   assert f['task'].item()==name and abs(f['eps'].item()-h/100)<1e-14 and f['methods'].tolist()==methods and f['budgets'].tolist()==BS
   assert f['seed'].item()==int.from_bytes(hashlib.sha256((name+'-shared').encode()).digest()[:6],'big')
   assert f['r'].shape==shapes
   a.append(f['r'])
 if not a:return methods,None
 a=np.array(a)
 assert np.all(np.isfinite(a)) and a.max()<=1 and a.min()>=0
 return methods,a
def summarize(partial=False):
 rows=[];contrasts=[];summary=[];precision=[]
 for name,query,dsname in zip(TASKS,groups,ds):
  methods,r=data(name,partial)
  if r is None:continue
  g=json.loads(Path('plans/'+name+'.json').read_text())
  z=np.minimum.accumulate(r,axis=0)
  mean=z.sum(0)*.02
  if partial:
   missing=1.1-.02*len(r)
   print(name,len(r),'at 6 calls current prefix and remaining upper bound',np.round(mean[:,3].mean(0),4),np.round(z[-1,:,3].mean(0)*missing,4))
   continue
  assert len(r)==55
  med=(z.mean(1)>.5).sum(0)*.02
  coarser=np.minimum.accumulate(r[1::2],axis=0).sum(0)*.04
  for j,b in enumerate(BS):
   tags=dict(plan=name,query=query,dataset=dsname,G=g['g'],k=g['k'],B=b,trials=N)
   record=tags.copy()
   record['PrivGauge_score']=methods[0]
   vals=mean[:,j,:].mean(0)
   record['PrivGauge']=vals[0]
   best=np.argmax(vals[1:])+1
   record['best_other']=methods[best];record['best_mean']=vals[best]
   for i,m in enumerate(methods):
    u=mean[:,j,i]
    rows.append({**tags,'method':m,'mean':u.mean(),'median':med[j,i],'se':u.std(ddof=1)/np.sqrt(N),'zero':1-z[0,:,j,i].mean(),'Pr_L_gt_1':z[50,:,j,i].mean(),'rejection_e1':r[49,:,j,i].mean(),'rejection_half':r[24,:,j,i].mean()})
    if not i:continue
    record[m]=u.mean()
    diff=mean[:,j,0]-u
    est=diff.mean();err=Z*diff.std(ddof=1)/np.sqrt(N)
    low,hi=est-err,est+err
    kind='higher' if low>0 else 'lower' if hi<0 else 'unclear'
    contrasts.append({**tags,'score':methods[0],'baseline':m,'PrivGauge':vals[0],'other':u.mean(),'gain':est,'lower':low,'upper':hi,'verdict':kind,'family':FAMILY})
    precision.append({**tags,'baseline':m,'fine':est,'coarse':(coarser[:,j,0]-coarser[:,j,i]).mean()})
    if m=='Adaptive':record.update(gain=est,lower=low,upper=hi,verdict=kind)
    if best==i:record.update(lead_best=est,best_lo=low,best_hi=hi,best_verdict=kind)
   summary.append(record)
 if partial:return
 d,p,q,v=map(pd.DataFrame,(rows,contrasts,summary,precision))
 assert len(q)==119 and len(p)==FAMILY and len(d)==455
 for table,label in [(d,'bounds'),(p,'contrasts'),(q,'summary'),(v,'resolution')]:
  f=D/(label+'.csv');table.to_csv(f,index=False,float_format='%.12g')
 print('paired family',len(p),'critical',Z,'max mean Pr(L>1)',d.Pr_L_gt_1.max())
 print(q.groupby('B').agg(J=('PrivGauge','mean'),A=('Adaptive','mean'),gain=('gain','mean'),wn=('verdict',lambda v:(v=='higher').sum()),ls=('verdict',lambda v:(v=='lower').sum()),allwins=('best_verdict',lambda v:(v=='higher').sum())).round(4).to_string())
 print('6 calls')
 print(q.query('B==6')[['plan','PrivGauge','Totals','Nested','Adaptive','OneInterval','gain','lower','upper','best_other','best_verdict']].round(4).to_string(index=False))
 print('vs Adaptive',q.verdict.value_counts().to_dict(),'vs best',q.best_verdict.value_counts().to_dict())
 print('resolution changes',v.eval('fine*coarse<0',engine='python').sum(),'of',len(v))
 print('crossings vs Adaptive',q[q.verdict!='higher'][['plan','B','gain','lower','upper']].round(5).to_string(index=False))
if __name__=='__main__':summarize('--progress' in sys.argv)
