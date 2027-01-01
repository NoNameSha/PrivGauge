"""Paired comparisons with balanced calls and midpoint classification."""
from native_service import *
from scipy.stats import binom
from paircalc import boundary, bounds, jc


def perr(e,d):
 return .5*np.exp(-e/2)/(np.cosh(e/(2*d)) if d%2 else 1.)
def table(B,d):
 n=B//2;u=bounds(n)
 post=jc(n,.5) if B<=310 else None
 idx=np.arange(n+1);e=idx[:,None]+idx[None,:]
 cp=perr(.5,d);h=binom.ppf(.05,B,cp)
 r=(.05-binom.cdf(h-1,B,cp))/binom.pmf(h,B,cp)
 v={'LR':u[:,None]<boundary(u[None,:],.5),'Pair':(e<h)+r*(e==h)}
 if post is not None:v['BayE']=post<.025
 return v
def invert(n,d,x,y):
 grid=np.arange(1,56)[:,None]/50
 u=bounds(n)
 bay=np.stack([jc(n,e) for e in grid.ravel()])
 a=bay[:,x,y]<.025
 b=u[x][None,:]<boundary(u[y][None,:],grid)
 err=x+y
 prob=perr(grid,d)
 f=binom.cdf(err[None,:]-1,2*n,prob)
 g=binom.pmf(err[None,:],2*n,prob)
 pp=np.clip((.05-f)/g,0,1)
 return {k:np.minimum.accumulate(v,axis=0) for k,v in dict(LR=b,BayE=a,Pair=pp).items()}
def run(key,N,Bmax,tag):
 t0=time.time();q=Design(key);d=q.d
 arr={};records=[];endpoints=[]
 for factor in (1,2):
  x,y=q.pair_data(N,Bmax,factor);arr[factor]=x,y
  p=perr(1/factor,d)
  assert abs((x[:,-1]+y[:,-1]).mean()/Bmax-p)<max(.0035, 6*np.sqrt(p*(1-p)/(N*Bmax)))
  status(key,'release',factor,round(time.time()-t0,1),p,(x[:,-1]+y[:,-1]).mean()/Bmax)
  for n in (1,3,8):
   est=invert(n,d,x[:,n-1],y[:,n-1])
   for method,v in est.items():
    L=.02*v.sum(0);endpoints.append(dict(task=key,method=method,arm=factor,B=2*n,L=L.mean(),SE=L.std(ddof=1)/np.sqrt(N),above=v[int(50/factor)].mean(),N=N))
  writecsv(tag+'-bounds-'+key,endpoints)
 for n in range(1,Bmax//2+1):
  v=table(2*n,d)
  for factor,(x,y) in arr.items():
   p=perr(1/factor,d)
   pmf=binom.pmf(np.arange(n+1),n,p)
   for method,fn in v.items():
    r=fn[x[:,n-1],y[:,n-1]];ex=pmf@(fn@pmf)
    if not SMOKE:assert abs(r.mean()-ex)<.001+6*np.sqrt(ex*(1-ex)/N)
    records.append(dict(task=key,method=method,arm=factor,B=2*n,rate=r.mean(),SE=r.std(ddof=1)/np.sqrt(N),exact=ex,N=N))
  if n%50==0:status('crossing sweep',n*2,round(time.time()-t0,1))
 writecsv(tag+'-dpa-'+key,records)
 for method in ['BayE','LR','Pair']:
  rows=[v for v in records if v['method']==method]
  c6=[r for r in rows if r['B']==6]
  z=[v['B'] for v in rows if v['arm']==1 and v['rate']>=.8]
  h=[v['B'] for v in rows if v['arm']==1 and v['exact']>=.8]
  status(key,method,[round(c['rate'],6) for c in c6],min(z,default=None),min(h,default=None))
 status('OK',key,round(time.time()-t0,1))
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
