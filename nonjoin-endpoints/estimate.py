"""Independent estimation pilot at six reports, no access to held-out data or service releases."""
from multi import *
def run(task):
 q=Design(task);start=time.time();n=16 if SMOKE else 1024
 pa=q.op=='distinct'
 opts=[(k,False) for k in ([1,2,3] if pa else [1,2,4,6,8,12])]
 if pa:opts+=[(6,True)]
 out=[]
 for k,pair in opts:
  rng=np.random.default_rng(seed(q.name+'eps-pilot'+str(k)))
  pos=np.arange(k)*(2 if pa and not pair else 1)
  x=rng.integers(0,2,(n,6,G,k),dtype=np.uint8)
  masks=x@(1<<pos);mu=q.tab[masks,np.arange(G)]-q.base
  p=-np.expm1(-1/q.d);y=mu+rng.geometric(p,mu.shape)-rng.geometric(p,mu.shape)
  v=np.ones((n,2));a=np.zeros_like(v)
  for h in range(2,111,2):
   z=score(q,x,y,h,'eps-pilot',pair)[:,-1][:,[0,-1]]
   v=np.minimum(v,z);a+=.02*v
  for j,method in enumerate(['PrivGauge','Adaptive']):
   out.append(dict(task=task,method=method,k=k,paired=pair,L=a[:,j].mean(),SE=a[:,j].std(ddof=1)/np.sqrt(n)))
  status(task,k,round(time.time()-start,1),a.mean(0))
 writecsv('estpilot-'+task,out)
 for name in ('PrivGauge','Adaptive'):
  w=max((r for r in out if r['method']==name),key=lambda r:r['L'])
  print('winner',name,w,flush=True)
 print('OK',task,flush=True)
if __name__=='__main__':run(sys.argv[1])
