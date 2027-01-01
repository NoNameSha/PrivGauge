from multi import *
from scipy.stats import norm
def confirm(key,rep,N=32768):
 q=Design(key);k=6 if rep else 3
 pos=np.arange(k)*(1 if rep else 2)
 rng=np.random.default_rng(seed('confirm-control-'+key+str(k)))
 x=rng.integers(0,2,(N,6,G,k),dtype=np.uint8)
 y=q.release(x@(1<<pos),2)
 vals=score(q,x,y,50,'confirm-control-'+str(k),rep)
 rows=[]
 for j,name in enumerate(['WN','Nested','Adaptive'] if rep else ['Nested','Adaptive']):
  a=vals[:,-1,j];se=a.std(ddof=1)/np.sqrt(N);m=a.mean();v=norm.ppf(.975)*se
  rows.append(dict(task=key,method=name,N=N,fp=m,se=se,lower=m-v,upper=m+v))
  print(key,k,name,'stored FP percent, MC SE, approx 95% MC interval',np.round(100*np.array([m,se,m-v,m+v]),4))
 writecsv('confirm'+str(k)+'-'+key,rows)
if __name__=='__main__':
 confirm(sys.argv[1],bool(int(sys.argv[2])),N=16 if SMOKE else 32768)
