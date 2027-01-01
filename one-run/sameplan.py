import math
from held import *
from scipy.stats import t as tdist
def run(z):
 key,k,full=z
 q=Design(key); cfg=load(key)
 out=dict(key=key,k=k,full=full)
 rows=cfg['all']
 def getr(m,i):
  a,=[w for w in rows[m][i::17] if w[1]==k]
  return a[2]
 methods2=methods+['X-rand','BT-rand']
 for factor in (1,2):
  d={}
  x,y=native(q,k,N,6,factor,'match-02')
  coins=rng('matched'+key+str(k)+str(factor))
  pred,conf=base.predict(q.op,q.d,k,y,coins)
  h=base.hits(x,pred,conf,coins.random(x.shape),6)
  assert np.all((x==pred).sum((1,2,3))==h[:,-1])
  v=pg(q,x,y,50,'matchedD')[:,5,:]
  d['PrivGauge'],d['Adaptive']=v.T
  for m in methods[2:]:
   r=getr(m,5)
   d[m]=get(k,6,m,r,h,False)
   if m!='fDP':d['X-rand' if m=='Xiang' else 'BT-rand']=randomized(r,h[:,r-1],False)
  out['d'+str(factor)]={m:summary(d[m]) for m in methods2}
  if factor==1:
   out['hit']=float(np.mean(h[:,-1])/(48*k))
   out['dDiff']={m:summary(d['PrivGauge']-d[m])for m in methods2[1:]}
   if full:
    v,o=invert(q,x,y,'matchedE')
    est={'PrivGauge':v[:,0],'Adaptive':v[:,1]}
    for m in methods[2:]:
     r=getr(m,16)
     est[m]=get(k,6,m,r,h,True)[0]
     if m!='fDP':est['X-rand' if m=='Xiang' else 'BT-rand']=randomized(r,h[:,r-1],True)
    out['e']={m:summary(est[m])for m in methods2}
    out['eDiff']={m:summary(est['PrivGauge']-est[m])for m in methods2[1:]}
 q.db.close()
 write(out,f'matched/{key}-{k}.json')
 print('DONE',key,k,full,flush=True)
def analyse():
 from collections import defaultdict
 import csv
 rows=[]
 for f in sorted(Path('matched').glob('*.json')):
  s=json.load(open(f)); key=s['key']; k=s['k']
  if s['full'] or key=='retail_having':
   print(key,k,'MAP-accuracy %.4f'%s['hit'],'matched P6',*[f'{s["d1"][m][0]*100:.2f}' for m in s['d1']],('E '+' '.join(f'{s["e"][m][0]:.4f}' for m in s['e'])if s['full']else ''))
  for m in s['d1']:
   rows.append(dict(task=key,k=k,method=m,p6=s['d1'][m][0],ctrl6=s['d2'][m][0],l6=s['e'][m][0] if s['full'] else ''))
 expected=set()
 for key in tasks:
  best=load(key)['plans']['PrivGauge'][5][1]
  for k in menu(key):
   full=k==best or which(key,k)
   if full or k==1 or key.endswith('having'):
    expected.update((key,k,m,bool(full)) for m in methods+['X-rand','BT-rand'])
 assert len(rows)==len(expected)
 assert {(r['task'],r['k'],r['method'],r['l6']!='') for r in rows}==expected
 with open('matched.csv','w')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 # MAP bit accuracy in HAVING by exact finite summation, including all suppressed reports.
 r=math.exp(-1); c=(1-r)/(1+r)
 for k in menu('retail_having'):
  j=np.arange(k+1)
  p=binom.pmf(j,k,.5)
  ls=[np.where(j>=6,r**(j-5)/(1+r),1-r**(6-j)/(1+r))]
  for y in range(6,max(6,k)):ls.append(c*r**np.abs(y-j))
  ls.append(r**(max(6,k)-j)/(1+r))
  L=np.stack(ls);assert np.allclose(L.sum(0),1.)
  accuracy=np.maximum(L@(p*j/k),L@(p*(1.-j/k))).sum()
  print('exact-having',k,round(accuracy,6),'rr',round(expit(.5),6))
if __name__=='__main__':
 if len(sys.argv)>1:analyse();sys.exit()
 base.thresholds(1536)
 jobs=[]
 for key in tasks:
  best=load(key)['plans']['PrivGauge'][5][1]
  for k in menu(key):
   full=(k==best or which(key,k))
   if full or k==1 or key.endswith('having'):jobs.append((key,k,full))
 with Pool(min(11, int(os.getenv("JOBS","2"))))as p:list(p.imap_unordered(run,sorted(jobs,key=lambda z:(not z[2],-z[1]))))
 print('MATCHED OK')

