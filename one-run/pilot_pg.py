from common_pg import *
from multiprocessing import Pool
def worker(z):
 key,k=z
 t=time.monotonic()
 q=Design(key);q.db.close()
 x,y=simulated(q,k,1024,16,'d')
 p=pg(q,x,y,50,'pilot-d').mean(0)
 x,y=simulated(q,k,1024,6,'e')
 a=invert(q,x,y,'pilot-e')[0].mean(0)
 write(dict(p=p.tolist(),e=a.tolist()),'tmp/pilot-'+key+'-'+str(k)+'.json')
 print('DONE',key,k,round(time.monotonic()-t,1),flush=True)
if __name__=='__main__':
 jobs=sorted([(key,k)for key in tasks for k in menu(key)],key=lambda z:(not which(*z),-z[1]))
 with Pool(min(10, int(os.getenv("JOBS","2"))))as pool:list(pool.imap_unordered(worker,jobs))
 print('ALL PILOTS OK')

