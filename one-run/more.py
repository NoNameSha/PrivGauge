from common_pg import *
import base
from multiprocessing import Pool
from scipy.stats import binom
from scipy.special import expit
def maxb(task):return 48 if task.endswith(('having','sum')) else 32
def job(z):
 task,k=z; B=maxb(task);n=1024
 q=Design(task);q.db.close()
 x,y=simulated(q,k,n,B,'long-D')
 coins=rng('long-pilot-'+task+str(k))
 p,c=base.predict(q.op,q.d,k,y,coins)
 u=coins.random(x.shape)
 h=(x==p).sum((2,3)).cumsum(1)
 rows=[]
 for b in range(17,B+1):
  M=k*8*b
  if task.endswith('having'):
   a=base.hits(x,p,c,u,b);v=base.ratevec(a)
   assert np.array_equal(a[:,-1],h[:,b-1])
   for i,m in enumerate(('Xiang','fDP')):
    j=np.argmax(v[i]);rows.append([b,m,v[i,j],k,j+1])
  w=np.mean(h[:,b-1]>=base.cuts[M-1,0])
  rows.append([b,'PAABT',w,k,M])
 return (task,rows)
def held(z):
 task,k,zs=z
 q=Design(task);n=4096
 B=max(z[0] for z in zs)
 vals=[]
 for fn in (1,2):
  x,y=native(q,k,n,B,fn,'test-long')
  coins=rng('long-test-'+task+str(k)+'-'+str(fn))
  p,c=base.predict(q.op,q.d,k,y,coins)
  u=coins.random(x.shape)
  hc=(x==p).sum((2,3)).cumsum(1)
  for b in sorted({z[0] for z in zs}):
   here=[z for z in zs if z[0]==b]
   need=[r for _,m,_,_,r in here if m!='PAABT']
   if need:h=base.hits(x,p,c,u,b,max(need))
   for bb,m,power,kk,r in here:
    hit=hc[:,b-1] if m=='PAABT' else h[:,r-1]
    prob=np.mean(hit>=base.cuts[r-1,int(m=='fDP')])
    vals.append([b,m,fn,prob,k,r])
 q.db.close()
 write(vals,f'long/{task}-{k}.json')
 print('DONE',task,k,B,flush=True)
if __name__=='__main__':
 base.cuts=base.cutoff(np.arange(1,8*12*48+1),.5)
 if sys.argv[1]=='pilot':
  allD={t:[]for t in tasks}
  jobs=[(t,k) for t in tasks for k in menu(t)]
  with Pool(min(10, int(os.getenv("JOBS","2")))) as p:
   for task,rows in p.imap_unordered(job,jobs):allD[task]+=rows
  out={}
  for t,lines in allD.items():
   out[t]=[]
   for b,m in sorted({(r[0],r[1])for r in lines}):
    choices=[v for v in lines if v[:2]==[b,m]]
    best=max(choices,key=lambda z:(z[2],-z[3],z[4]))
    out[t].append(best)
   print(t,'estimated maxima',[(m,round(max(z[2] for z in out[t] if z[1]==m),3)) for m in sorted({v[1] for v in lines})])
  write(out,'long-lock.json')
 else:
  locks=json.load(open('long-lock.json'));jobs=[]
  for key,rows in locks.items():
   for k in sorted({r[3] for r in rows}):
    jobs.append((key,k,[v for v in rows if v[3]==k]))
  with Pool(min(9, int(os.getenv("JOBS","2")))) as p:list(p.imap_unordered(held,sorted(jobs,key=lambda z:-z[1])))
  print('LONG FINISHED')

