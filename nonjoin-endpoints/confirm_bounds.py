from multi import *
from scipy.stats import t
# A fresh check of the within-report comparisons, independent of both pilots and the first endpoint evaluation.
def go(name):
 q=Design(name);N=16 if SMOKE else 2048;out=[]
 for k in ([3,6] if name.endswith('distinct') else [12]):
  rep=(k==6); pos=np.arange(k)*(2 if k==3 else 1)
  x=np.random.default_rng(seed('validation-'+name+str(k))).integers(0,2,(N,6,G,k),dtype=np.uint8)
  y=q.release(x@(1<<pos),1)
  s=np.ones((N,3 if rep else 2)); acc=np.zeros_like(s)
  for h in range(2,111,2):
   a=score(q,x,y,h,'validation'+str(k),rep)[:,-1]
   s=np.minimum(s,a);acc+=s*.02
   if h==50:z=a.copy()
  for title,v in [('power',z),('lower',acc)]:
   for j in ([2,1] if rep else [1]):
    d=v[:,0]-v[:,j];se=d.std(ddof=1)/np.sqrt(N)
    r=se*t.isf(.05/(2*22),N-1)
    row=dict(task=name,k=k,metric=title,method='WN' if rep else 'Nested',baseline='Adaptive' if j==v.shape[1]-1 else 'Nested',N=N,ours=v[:,0].mean(),other=v[:,j].mean(),diff=d.mean(),SE=se,low=d.mean()-r,high=d.mean()+r)
    out.append(row)
    print(name,k,title,row['baseline'],*[round(row[z],5) for z in ('ours','other','diff','low','high')],flush=True)
 writecsv('recheck-'+name,out)
 print('OK',name,flush=True)
if __name__=='__main__':go(sys.argv[1])
