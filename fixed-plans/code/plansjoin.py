"""Public self-join plan benchmark, add/remove adjacency, scale = full sensitivity at epsilon one."""
import os,sys,hashlib,json
from pathlib import Path
import numpy as np
import grid_study as gs
from collections import Counter
from math import ceil
from itertools import product
from sample import _sample,_means
ROOT=Path.cwd()
N=1024
B=16
TASKS=['Retail_product','Beijing_station','Click_date','RetailD','ChicagoD','RetailS2','RetailS3','RetailC','BeijingC']
PRIOR=TASKS[:]
NEW=["BeijingD","BeijingS3","BeijingS2","ClickD","ClickS3","ClickS2","ChicagoC","ClickC"]
TASKS=PRIOR+NEW
profile=Path(os.environ['CATS'])
def get(task):
 assert task in TASKS
 count='_' in task
 src=profile/('catalog.json' if count else 'catalogues.json')
 a=json.loads(src.read_text())[task]
 if count:
  sizes=a['capacities']
  assert len(sizes)==a['groups'] and min(sizes)>=128
  a={'groups':[dict(L=z,R=z,rows=[[1,1]]*128) for z in sizes],'Delta':2*max(sizes)-1}
 d=int(a['Delta']);k=len(a['groups'][0]['rows'])
 details=dict(task=task,original=hashlib.sha256(src.read_bytes()).hexdigest(),n=N,budget=B,delta=d,g=len(a['groups']),k=k,epsilon=1,groups=a['groups'])
 pack=[];peak=0
 for group in a['groups']:
  sizes,states,mult,centers,rows=gs.structure(group)
  assert sum(sizes)==k
  c=centers-centers[0]
  for axis,_ in enumerate(sizes):
   inc=np.diff(c.reshape(tuple(v+1 for v in sizes)),axis=axis)
   assert 0<=inc.min()<=inc.max()<=d
   peak=max(peak,int(inc.max()))
  if count:depth=steps=0
  else:
   depth,spacing=(6,16) if k<=6 else (4,4)
   steps=max(1,ceil(int(c[-1])*spacing/d))
  pack.append((sizes,states,mult,c,steps,depth))
 details['max_increment']=peak
 details['effective_eps']=peak/d
 txt=json.dumps(details,sort_keys=True,indent=1)
 return details,pack,txt,hashlib.sha256(txt.encode()).hexdigest()
def load(task,n=N,b=B):
 a,pack,txt,digest=get(task)
 dst=ROOT/'inputs'/(task+'.npz')
 if not dst.exists():
  (ROOT/'plans'/(task+'.json')).write_text(txt)
  _sample(task,a,pack,digest,dst)
 with np.load(dst) as z:
  assert z['task']==task and z['scale']==a['delta'] and z['digest']==digest and z['epsilon']==1
  x,y=z['X'],z['Y']
 assert x.shape==(N,B,a['g'],a['k']) and x.shape[:-1]==y.shape and x.max()<=1
 return np.ascontiguousarray(x[:n,:b]),np.ascontiguousarray(y[:n,:b]),a['delta'],pack
if __name__=='__main__':
 import opendp.prelude as dp,importlib.metadata
 print('OpenDP',importlib.metadata.version('opendp'))
 for task in TASKS:
  x,y,d,ls=load(task)
  a,_,_,_=get(task)
  law=dp.m.make_laplace(dp.vector_domain(dp.atom_domain(T='i64')),dp.l1_distance(T='i64'),scale=float(d))
  assert law.map(d)<=1+1e-12
  print(task,x.shape,d,a['max_increment'],a['effective_eps'],law.map(d),np.round((y-_means(x,ls)).astype(float).std()/d,4),flush=True)
