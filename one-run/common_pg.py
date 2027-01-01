import json,os,numpy as np,sys,time,pathlib
from pilot import menu, which, xdata
from multi import score, Design, G, tasks, seed
from pathlib import Path
from streams import scope
def rng(tag):
 return np.random.default_rng(seed("prvg-one-run-6-0101-"+scope(tag)))
def simulated(q,k,n,B,tag):
 g=rng(q.name+f"/pilot/{tag}/{k}")
 x,m=xdata(q.name,k,g,n,B)
 mu=q.tab[m,np.arange(G)]-q.base
 h=-np.expm1(-1/q.d)
 y=mu+g.geometric(h,mu.shape)-g.geometric(h,mu.shape)
 if q.op=='having':y=np.where(y<6,-10009,y)
 return x,y
def write(data,name):
 tmp=Path(name+'.part')
 tmp.write_text(json.dumps(data,separators=(',',':'),default=lambda x:x.item(),allow_nan=False))
 tmp.replace(name)
def native(q,k,n,B,factor,phase):
 x,m=xdata(q.name,k,rng(q.name+f"/{phase}/{k}/{factor}"),n,B)
 y=q.release(m,factor)
 return x,y
def pg(q,x,y,h,tag):
 return score(q,x,y,h,scope(tag),which(q.name,x.shape[-1]))[:,:,[0,-1]]
def invert(q,x,y,tag):
 out=np.zeros((len(x),2));prefix=np.ones_like(out)
 for h in range(2,111,2):
  v=pg(q,x,y,h,tag)[:,-1]
  prefix=np.minimum(v,prefix)
  out+=.02*prefix
  if h==102:over=prefix.copy()
 return out,over

