from common_pg import *
import base
from lock import methods, menu
from scipy.stats import binom
from scipy.special import expit
from multiprocessing import Pool
import traceback
N=4096
def load(key):
 return json.loads(Path('lock-'+key+'.json').read_text())
def summary(arr):
 return [float(arr.mean()),float(arr.std(ddof=1)/np.sqrt(len(arr)))]
def get(k,b,m,r,hits,est):
 j=1 if m=='fDP' else 0
 u=hits[:,r-1]
 if est:
  vals=base.inv[j,r-1,u]*.02
  over=(u>=base.gr[50,r-1,j])
  return vals,over.astype(float)
 crit=base.cuts[r-1,j]
 return (u>=crit).astype(float)
def randomized(r,h,est):
 def z(i):
  p=expit(i/100.)
  c=base.gr[i//2-1,r-1,0]-1 if est else base.cuts[r-1,0]-1
  w=np.clip((.05-binom.sf(c,r,p))/binom.pmf(c,r,p),0.,1.)
  return (h>c)+w*(h==c)
 if not est:return z(50)
 return .02*np.minimum.accumulate(np.stack([z(i)for i in range(2,111,2)])).sum(0)
def work(z):
 key,k=z
 start=time.time()
 locks=load(key)
 plan=locks['plans']
 pgs=methods[:2]
 others=methods[2:]
 # Independent plan selection per question, identical held-out reports for matches.
 wanted=[(nm,b,plan[nm][b-1][2]) for nm in methods for b in range(1,18) if plan[nm][b-1][1]==k]
 assert len(wanted)
 q=Design(key)
 det=[v for v in wanted if v[1]<=16]
 est=[v for v in wanted if v[1]==17]
 B=max([6]+[b for nm,b,r in det])
 pbase=max([0]+[b for nm,b,r in det if nm in pgs])
 ebase=any(n in pgs for n,b,r in est)
 results={}
 for fn in [1,2]:
  x,y=native(q,k,N,B,fn,'test-01')
  rand=rng(key+str(k)+str(fn)+'tie')
  pred,conf=base.predict(q.op,q.d,k,y,rand)
  u=rand.random(x.shape)
  if pbase:
   pgpoints=pg(q,x[:,:pbase],y[:,:pbase],50,'held-D')
  if fn==1 and ebase:
   vals,overs=invert(q,x[:,:6],y[:,:6],'held-E')
  for b in sorted({b for n,b,r in wanted}):
   if b==17 and fn==2:continue
   here=[(n,r) for n,bb,r in wanted if bb==b]
   rmax=max(r for n,r in here)
   if rmax>0:
    h=base.hits(x,pred,conf,u,6 if b==17 else b,rmax)
   for n,r in here:
    key1=n+':'+str(b)+':'+str(fn)
    if b==17:
     if n in pgs:
      v=vals[:,pgs.index(n)];o=overs[:,pgs.index(n)]
      sf=None
     else:
      v,o=get(k,b,n,r,h,True)
     out=[*summary(v),float(1.-o.mean())]
    else:
     v=pgpoints[:,b-1,pgs.index(n)] if n in pgs else get(k,b,n,r,h,False)
     out=summary(v)
    if n in ('Xiang','PAABT') and b in (6,17):out+=[float(randomized(r,h[:,r-1],b==17).mean())]
    results[key1]=out
  del pred,conf,x,y,u
 q.db.close()
 write({'k':k,'key':key,'n':N,'metrics':results},'hold/'+key+'-'+str(k)+'.json')
 print('DONE',key,k,round(time.time()-start,1),flush=True)
if __name__=='__main__':
 base.thresholds(1536)
 jobs=[]
 for key in tasks:
  plan=load(key)['plans']
  jobs.extend((key,k) for k in sorted({row[1] for m in methods for row in plan[m]}))
 jobs.sort(key=lambda z:-z[1])
 print('launch',len(jobs),flush=True)
 with Pool(min(12, int(os.getenv("JOBS","2")))) as pool:list(pool.imap_unordered(work,jobs))
 print('FINISHED',flush=True)

