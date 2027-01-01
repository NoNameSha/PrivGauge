"""Real public catalogues; vectorized DuckDB queries and OpenDP releases. No inputs persisted."""
import os,sys,time,hashlib,json,math,csv,importlib.metadata as md
from pathlib import Path
import numpy as np
import duckdb, opendp.prelude as dp
dp.enable_features("contrib")
catalog=Path(os.environ['CATALOGUES'])
SMOKE = os.environ.get('SMOKE','0') == '1'
G=8
tasks=['retail_count','retail_sum','retail_distinct','click_count','click_distinct','retail_having','click_having']
def seed(tag):return int.from_bytes(hashlib.sha256(('nonjoin::136::'+tag).encode()).digest()[:6],'big')
def status(*args):print(*args,flush=True)
def writecsv(name,records):
 assert len(records)>0
 p=Path(name+'.csv')
 with open(p.with_suffix('.partial'),'w') as f:
  w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
 p.with_suffix('.partial').rename(p)
def measure(z,scale):
 a=np.ascontiguousarray(z,dtype='int64')
 m=dp.m.make_laplace(dp.vector_domain(dp.atom_domain(T='i64')),dp.l1_distance(T='i64'),scale=float(scale))
 assert abs(m.map(int(scale))-1)<1e-10
 out=np.empty(a.size,dtype=np.int64)
 for i in range(0,a.size,65536):
  out[i:i+65536]=m(a.ravel()[i:i+65536].tolist())
 return out.reshape(a.shape)
class Design:
 def __init__(self,key):
  self.name=key;ds,op=key.split('_');self.op=op
  self.k=6 if op=='distinct' else 12;self.d=1000 if op=='sum' else 1
  self.F=20 if op=='sum' else 10
  self.expr={'sum':'sum(least(1000,v))','distinct':'count(distinct v)','count':'count(*)','having':'count(*)'}[op]
  self.db=duckdb.connect(':memory:',config=dict(threads=1,temp_directory=os.environ['TMPDIR']))
  self.db.execute('create table t(g int,rid bigint,v bigint,j int)')
  f=catalog/(ds+('_sum.json' if op=='sum' else '_ids.json'))
  data=json.loads(f.read_text())
  if op=='sum':data=data['groups']
  rows=[]
  for g,info in enumerate(data):
   cand=info[dict(sum='candidates',distinct='paired',count='many',having='many')[op]]
   assert len(info['anchors'])==self.F and len(cand)==self.k
   if op=='distinct':assert len(set(v for r,v in cand))==3 and all(cand[j][1]==cand[j+1][1] for j in (0,2,4))
   for j,(r,v) in enumerate(info['anchors']+cand):rows.append((g,int(r),int(v),max(-1,j-self.F)))
  assert len(set(r for g,r,v,j in rows))==G*(self.F+self.k)
  self.db.executemany('insert into t values (?,?,?,?)',rows)
  # Every mask on the actual records, including checking adjacent changes.
  y=self.query(np.repeat(np.arange(1<<self.k)[:,None],G,axis=1));self.base=y[0].copy();self.tab=y
  bits=np.arange(1<<self.k,dtype=np.int64)
  mu=(sum(((bits>>(j*2))&3)>0 for j in range(3)) if op=='distinct' else sum((bits>>j)&1 for j in range(self.k)))
  assert np.all(y-self.base==self.d*mu[:,None])
  low=63 if op=='having' else 0; high=low+(64 if op=='having' else 1)
  assert (low^high).bit_count()==1
  assert all(y[high]-y[low]==self.d)
  assert self.d==max(int(np.abs(y-y[bits^(1<<i)]).max()) for i in range(self.k))
  self.pair=(low,high)
  if op=='having':assert np.all(y[low]==16) and np.all(y[high]==17)
  status(key,'delta',self.d,'mask checks',len(bits)*G,'sha',hashlib.sha256(f.read_bytes()).hexdigest(),'packages',[(k,md.version(k)) for k in ['opendp','duckdb','numpy','scipy']])
 def query(self,masks):
  # row b of the result is one vector report before noise.
  m=np.asarray(masks,np.int64).reshape(-1,G)
  out=[]
  for a in range(0,len(m),4096):
   sl=m[a:a+4096]
   inp=np.stack((np.arange(sl.size),sl.ravel()))
   z=self.db.execute('select column0, '+self.expr+' as q from inp join t on (column0%8=g) where j=-1 or (column1 & (1::bigint<<greatest(j,0)))<>0 group by column0 order by column0').fetchnumpy()
   assert np.array_equal(z['column0'],inp[0])
   out.append(np.asarray(z['q'],dtype=np.int64).reshape(sl.shape))
  return np.concatenate(out).reshape(masks.shape)
 def release(self,masks,factor):
  z=self.query(masks)
  assert np.array_equal(z,self.tab[masks,np.arange(G)])
  y=measure(z,factor*self.d)
  if self.op=='having':y=np.where(y<16,-9999,y)
  return y-self.base
 def pair_data(self,n,B,factor):
  assert B>=16 and B%2==0
  # Fixed pair. Only group zero changes, the other seven coordinates have identical laws.
  mask=np.full((n,16,G),self.pair[0],np.int64)
  mask[:,1::2,0]=self.pair[1]
  y=self.release(mask,factor)[:,:,0]
  lo,hi=self.tab[list(self.pair),0]-self.base[0]
  if B>16:
   z=np.tile([lo,hi],(n,(B-16)//2))
   ext=measure(z,factor*self.d)
   if self.op=='having':ext=np.where(ext<6,-10009,ext)
   y=np.column_stack((y,ext))
  dif=2*y-(lo+hi)
  rng=np.random.default_rng(seed(self.name+str(factor)+'midpoint'))
  label=(dif>0)|((dif==0)&(rng.random(y.shape)<.5))
  return label[:,::2].cumsum(1,dtype=np.int16),(~label[:,1::2]).cumsum(1,dtype=np.int16)
if __name__=='__main__':
 for k in tasks:
  q=Design(k)
  u,v=q.pair_data(8,18,1)
  status('smoke',k,u.shape,v.shape)
  q.db.close()
