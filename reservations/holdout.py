"""Reissue each chosen plan using fresh DuckDB/OpenDP evaluation prefixes."""
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from multi import Design, score, status
from pilot import NE, LEVELS, names, tag, which, xdata, rng0, lcb
def score_part(i):
 # Each split evaluates fresh records rather than reusing the public pilots.
 start=i*NE//4;stop=(i+1)*NE//4
 s=slice(start,stop)
 key=q.name;paired=which(key,k)
 lab=tag+"test"+str(k)+"-"+str(i)
 a,b=report[1]
 x=a[s];y=b[s]
 power=score(q,x,y,50,lab,paired)[:,:,[0,-1]]
 a,b=report[2]
 control=score(q,a[s],b[s],50,lab+'ctrl',paired)[:,:,[0,-1]]
 z=np.ones((stop-start,2));lower=np.zeros_like(z);sf=np.ones_like(z);cov=np.ones_like(z)
 if need_inv:
  for h in LEVELS:
   v=score(q,x[:,:6],y[:,:6],h,lab+'L',paired)[:,5][:,[0,-1]]
   z=np.minimum(z,v)
   lower+=.02*z
   if h<=100:sf-=.02*z
   if h==102:cov-=z
  assert np.all(sf>=-1e-10) and np.all(sf+lower>=1-1e-10) and np.all(sf+lower<=1+.10000001)
 return power,control,lower,sf,cov
if __name__=='__main__':
 t0=time.time();key=sys.argv[1]
 cfg=json.load(open('lock-'+key+'.json'))
 dkeys={cfg[m]['selected'][1] for m in names if cfg[m]['selected']}
 ekeys={cfg[m]['estimate'][0] for m in names}
 obs={}
 for k in sorted(dkeys|ekeys):
  need_inv=k in ekeys
  q=Design(key)
  report={}
  for factor in (1,2):
   rng=rng0(key,'holdout',k,factor)
   x,ms=xdata(key,k,rng,NE,16)
   report[factor]=x,q.release(ms,factor)
  q.db.close()
  status(key,k,'release',time.time()-t0)
  with mp.get_context('fork').Pool(4) as pool:
   rows=pool.map(score_part,range(4))
  p,c,L,sf,cov=[np.concatenate(s,axis=0) for s in zip(*rows)]
  assert p.shape==c.shape==(NE,16,2)
  status(key,k,'scored',time.time()-t0)
  for j,name in enumerate(names):
   rr=p[:,:,j].mean(0);ff=c[:,:,j].mean(0)
   budget=cfg[name]['selected']
   if budget is not None and budget[1]==k:
    B=budget[0]
    if not 1<=B<=len(rr):raise ValueError('Reservation outside the simulated budget grid')
    t=B-1;v=rr[t];w=ff[t]
    bd=np.flatnonzero(rr>=.8)
    obs[name+'-d']=dict(B=B,k=k,ppilot=budget[2],Lpilot=budget[3],p=v,fp=w,lcb=lcb(v,NE,14),ucbFP=1.-lcb(1.-w,NE,14),B80=int(bd[0])+1 if len(bd) else None,p6=rr[5],fp6=ff[5],allpower=rr.tolist(),allcontrol=ff.tolist())
   if cfg[name]['estimate'][0]==k:
    obs[name+'-e']=dict(k=k,L=L[:,j].mean(),sf=sf[:,j].mean(),cov=cov[:,j].mean(),covLCB=lcb(cov[:,j].mean(),NE,14),LSE=L[:,j].std(ddof=1)/np.sqrt(NE),sfSE=sf[:,j].std(ddof=1)/np.sqrt(NE))
  if len(ekeys)==1 and need_inv:
   D=L[:,0]-L[:,1];S=sf[:,1]-sf[:,0]
   obs['paired_meanDiff']=D.mean(); obs['paired_se']=D.std(ddof=1)/np.sqrt(NE)
   obs['paired_sfDiff']=S.mean(); obs['paired_sfSE']=S.std(ddof=1)/np.sqrt(NE)
 out=dict(key=key,N=NE,obs=obs)
 with open('held-'+key+'.json','x')as f:json.dump(out,f)
 status(key,'done',time.time()-t0)
