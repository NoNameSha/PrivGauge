from common_pg import *
import base as base
from multiprocessing import Pool
methods=['PrivGauge','Adaptive','Xiang','fDP','PAABT']
def pgfile(key,k):return json.loads(Path('tmp/pilot-'+key+'-'+str(k)+'.json').read_text())
def pick(out,name,v,j,B,k):
 idx=-1 if name=='PAABT' else int(np.argmax(v[j]))
 r=(len(v[j]) if name=='PAABT' else idx+1)
 out[name].append([float(v[j,idx]),k,r])
def pilot(key):
 q=Design(key);q.db.close()
 rows={nm:[] for nm in methods}
 for k in menu(key):
  pgdata=pgfile(key,k)
  for tag,bmax in [('d',16),('e',6)]:
   x,y=simulated(q,k,1024,bmax,tag)
   gen=rng('coins/'+key+str(k)+tag)
   pred,conf=base.predict(q.op,q.d,k,y,gen)
   u=gen.random(x.shape)
   for b in ([6] if tag=='e' else range(1,17)):
    h=base.hits(x,pred,conf,u,b)
    v=base.lvec(h) if tag=='e' else base.ratevec(h)
    record={nm:[] for nm in methods}
    for nm,j in [('Xiang',0),('fDP',1),('PAABT',0)]:pick(record,nm,v,j,b,k)
    for j,nm in enumerate(methods[:2]):
     z=pgdata['e'][j] if tag=='e' else pgdata['p'][b-1][j]
     record[nm].append([z,k,0])
    for nm in methods:rows[nm].append(record[nm][0])
 lock={m:[] for m in methods}
 for m in methods:
  for j in range(17):
   cand=rows[m][j::17]
   assert len(cand)==len(menu(key))
   chosen=max(cand,key=lambda z:(z[0],-z[1],z[2]))
   if chosen[0]==0 and m in ('Xiang','fDP'):
    chosen=chosen[:2]+[8*chosen[1]*(6 if j==16 else j+1)]
   lock[m].append(chosen)
 write({'key':key,'plans':lock,'all':rows},'lock-'+key+'.json')
 print('LOCK',key, ' '.join('%s=d%d/%d e%d/%d'%(nm,*lock[nm][5][1:],*lock[nm][16][1:])for nm in methods),flush=True)
def check():
 for r in list(range(1,577))+list(range(580,1537,4)):
  tests=[(.5,base.cuts[r-1,1])]
  if r<=576:tests.extend((float((i+1)/50),base.gr[i,r-1,1]) for i in ([0,10,24,42,54] if r%8 else range(55)))
  for e,t in tests:
   if t<=r:assert base.reject_fd(2*r,int(t),r,e),(r,t,e,'not rejected')
   assert not base.reject_fd(2*r,int(t)-1,r,e),(r,t,e,'rejected')
 print('fdp recursion verified',flush=True)
if __name__=='__main__':
 base.thresholds(1536)
 with Pool(min(7, int(os.getenv("JOBS","2")))) as pl:pl.map(pilot,tasks)
 check()
 print('OK')

