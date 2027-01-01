from native_service import *
import scores as sc
import ctypes as ct
from math import comb
from grid import paired_grid
lib=sc.LIB
func=lib.categorical
func.argtypes=[ct.c_int]*5+[ct.c_double,ct.c_uint64]+[ct.c_void_p]*6
func.restype=None
def cat(x,y,e,seed0,threshold):
 n,b,g,k=x.shape
 r=np.exp(-1.);j=np.arange(k+1)
 assert threshold>0
 L=np.exp(-np.abs(j[None,:]-j[:,None]))
 missing=np.where(j>=threshold,r**(j-threshold+1)/(1+r),1-r**(threshold-j)/(1+r))
 L=np.column_stack((L,missing))
 y=np.where(y<threshold,k+1,np.minimum(y,k))
 L=np.ascontiguousarray(np.tile(L.T[None,:,:],(g,1,1)),np.float64)
 y=np.ascontiguousarray(y,np.int32);x=np.ascontiguousarray(x,np.uint8)
 c,t=sc.adaptive_cutoffs(g*b*k,e);out=np.zeros((n,b,3),np.float64)
 func(k,g,n,b,k+2,e,seed0,*[a.ctypes.data for a in (L,y,x,c,t,out)])
 return out
def score(q,x,y,h,tag,paired):
 k=x.shape[-1];e=h/100.;st=seed('score'+q.name+tag)
 if q.op=='having':v=cat(x,y,e,st,6)
 else:
  if paired:
   grid=paired_grid(h)
  else:
   grid=Path(f'tmp/{q.name}-{k}-{os.getpid()}.grid')
   if not grid.exists():grid.write_text((f'1 {k}\n'+''.join(f'{j*q.d} {j} {comb(k,j)}\n' for j in range(k+1)))*G)
  assert grid.exists()
  v=sc.evaluate(grid,paired,e,float(q.d),st,y,x)
 assert np.isfinite(v).all() and v.min()>=-1e-12 and v.max()<=1+1e-10
 return v[:,:,[0,-1]] if not paired else v[:,:,[0,2,3]]
def select(q):
 # Public pilot only, CSPRNG service output is not used to choose an input.
 t=time.time();pa=q.op=='distinct'
 opts=[(k,False) for k in ([1,2,3] if pa else [1,2,4,6,8,12])]
 if pa:opts+=[(6,True)]
 pilots=[];n=16 if SMOKE else 1024
 for k,pair in opts:
  rng=np.random.default_rng(seed(q.name+'pilot'+str(k)))
  pos=np.arange(k)*(2 if pa and not pair else 1)
  x=rng.integers(0,2,(n,16,G,k),dtype=np.uint8)
  masks=x@(1<<pos);mu=q.tab[masks,np.arange(G)]-q.base
  p=-np.expm1(-1/q.d);y=mu+rng.geometric(p,mu.shape)-rng.geometric(p,mu.shape)
  r=score(q,x,y,50,'pilot',pair).mean(0)
  for name,i in [('PrivGauge',0),('Adaptive',-1)]:
   z=np.flatnonzero(r[:,i]>=.8)
   pilots.append(dict(task=q.name,method=name,k=k,paired=pair,B80=int(z[0])+1 if z.size else 17,power6=r[5,i],power16=r[15,i]))
 winner={}
 for name in ['PrivGauge','Adaptive']:
  win=min((r for r in pilots if r['method']==name),key=lambda r:(r['B80'],-r['power6'],-r['power16'],r['k']))
  winner[name]=win
  status('pilot',name,win,'elapsed',round(time.time()-t,3))
 writecsv('pilot-'+q.name,pilots)
 return winner
def main(key,N=8192,LN=1024,tag='main'):
 start=time.time()
 q=Design(key);w=select(q)
 opts=[(q.k,q.op=='distinct')]
 if q.op=='distinct':opts.append((3,False))
 for v in w.values():
  if (v['k'],v['paired']) not in opts:opts.append((v['k'],v['paired']))
 for k,pair in opts:
  lab=tag if (k,pair)==opts[0] else tag+str(k)
  pos=np.arange(k)*(2 if q.op=='distinct' and not pair else 1)
  names=['WN','Nested','Adaptive'] if pair else ['Nested','Adaptive']
  rates=[];ep=[]
  for factor in [1,2]:
   rng=np.random.default_rng(seed(key+lab+str(factor)))
   x=rng.integers(0,2,(N,16,G,k),dtype=np.uint8);masks=x@(1<<pos)
   y=q.release(masks,factor)
   status('release',key,lab,factor,round(time.time()-start,2))
   r=score(q,x,y,50,str(factor)+lab,pair)
   for j,name in enumerate(names):
    for b in range(1,17):
     v=r[:,b-1,j];rates.append(dict(task=key,k=k,method=name,arm=factor,B=b,rate=v.mean(),SE=v.std(ddof=1)/np.sqrt(N),N=N))
    u=r[:,:,j].mean(0)
    status(key,lab,factor,name,'6',u[5],'80%',np.where(u>=.8)[0][:1]+1,'at16',u[-1],round(time.time()-start,2))
   writecsv(lab+'-power-'+key,rates)
   if factor==2:continue
   # Prefix inversion with the same uniform random tie as in the manuscript.
   l=np.zeros((LN,3,len(names)));z=np.ones_like(l)
   for h in range(2,111,2):
    v=score(q,x[:LN],y[:LN],h,str(factor)+lab,pair)
    if h==50:assert np.allclose(v,r[:LN],atol=1e-10)
    z=np.minimum(z,v[:,[1,5,15]])
    if h==102:over=z.copy()
    l+=z*.02
    if h%20==0:status('levels',key,h,round(time.time()-start,2))
   for i,b in enumerate([2,6,16]):
    for j,name in enumerate(names):
     a=l[:,i,j];ep.append(dict(task=key,k=k,method=name,B=b,L=a.mean(),SE=a.std(ddof=1)/np.sqrt(LN),above=over[:,i,j].mean(),N=LN))
   writecsv(lab+'-endpoints-'+key,ep)
   status(key,'mean lower',l.mean(0),round(time.time()-start,2))
 status('OK',key,round(time.time()-start,2))
if __name__=='__main__':
 if SMOKE:main(sys.argv[1],N=16,LN=8)
 else:main(sys.argv[1])
