"""Compare terminal fixed-budget inversions on the archived inputs and reports. No service calls."""
import os,sys,time,json,statistics,gc
import numpy as np
from pathlib import Path
import ctypes as c
from plansjoin import TASKS,NEW,PRIOR,get,load
from bound import seed
from grid_study import adaptive_cutoffs
from itertools import islice
from analyze import data,BS
from resource import getrusage, RUSAGE_SELF
clock=time.perf_counter_ns
cpu=time.process_time_ns
def resident():
 return int(next(l.split()[1] for l in Path('/proc/self/status').read_text().splitlines() if l.startswith('VmRSS:')))
def buffer(x):return c.c_void_p(x.ctypes.data)
N=21
def main(name,method):
 assert name in TASKS
 code={'WN':0,'Nested':1,'Adaptive':2}[method]
 x,y,s,ls=load(name)
 y=np.ascontiguousarray(y,dtype=np.int64)
 x=np.ascontiguousarray(x,dtype=np.uint8)
 g,k=x.shape[-2:]
 stem=Path('timing')/f'{name}-{method}'
 lib=c.CDLL('code/invert.so')
 lib.prepare.argtypes=[c.c_int]*3+[c.c_double,c.c_char_p]
 lib.prepare.restype=None
 lib.invert.argtypes=[c.c_int,c.c_uint64]+[c.c_void_p]*5+[c.c_int]
 lib.invert.restype=c.c_double
 grid=stem.with_suffix('.cache')
 # Extract one method only. Headers are identical to the calibrated grids.
 with grid.open('w') as fp:
  for h in (range(2,111,2) if code==0 else [2]):
   rows=iter(Path(f'grids/{name}_{h:03d}.grid').read_text().splitlines())
   def copy():
    line=next(rows)
    fp.write(line+'\n')
    return line
   for a,b,m,cent,step,dep in ls:
    for z in range(len(cent)+1):copy()
    if dep:
     for j in range(int(copy() if not code else next(rows))):
      for _ in range(int(copy() if not code else next(rows))):
       if not code:copy()
       else:next(rows)
     for j in range(int(next(rows))):
      for _ in range(int(next(rows))):next(rows)
   assert not list(rows)
   del rows,copy
 gc.collect()
 libc=c.CDLL(None);libc.malloc_trim(0)
 before=resident()
 raw=grid.stat().st_size
 out=[]
 for B in (2,6,16):
  if B==2 or code==2:
   start=clock();start0=cpu()
   if B==2:lib.prepare(code,k,g,s,os.fsencode(grid))
   if code==2:
    cc,tt=map(np.stack,zip(*(adaptive_cutoffs(B*g*k,h/100) for h in range(2,111,2))))
    assert cc.shape==tt.shape==(55,B*g*k+1)
    assert cc.dtype==np.int32 and tt.dtype==np.float64 and cc.flags.c_contiguous and tt.flags.c_contiguous
   else:
    cc=np.zeros(1,np.int32);tt=np.zeros(1)
   sec=(clock()-start)/1e9;sec0=(cpu()-start0)/1e9
   rss=resident()
  by=raw+(55*((k+2)**2+(k+1))*8 if code==1 else cc.nbytes+tt.nbytes if code==2 else 0)
  scores=np.empty(55,np.float64)
  st=seed(name+'-shared')
  def one(i,prefix=0):
   return lib.invert(B,st+i,buffer(y[i]),buffer(x[i]),buffer(cc),buffer(tt),buffer(scores),prefix)
  # Compare the single-method kernel with stored reference results. In this check only,
  # advance the Adaptive tie RNG over the shorter prefixes as in the batch study.
  if B==2: names,expected=data(name)
  err=0.
  for i in (0,2):
   lb=one(i,1)
   err=max(err,float(np.abs(scores-expected[:,i,BS.index(B),names.index(method)]).max()))
   assert err<1e-9,(name,method,B,err)
  one(0)
  traces=[]
  for i in range(1,N+1):
   z0=clock(); z1=cpu()
   lb=one(i)
   cns=cpu()-z1;ns=clock()-z0
   assert 0<=lb<=1.1000001 and abs(lb-.02*np.minimum.accumulate(scores).sum())<1.e-10
   traces.append((int(ns),int(cns)))
  vals=np.array(traces)*1e-6
  out.append(dict(plan=name,method=method,B=B,g=g,k=k,trials=N,init_s=sec,init_cpu=sec0,
             wall_ms=float(np.median(vals[:,0])),cpu_ms=float(np.median(vals[:,1])),
             peak_delta_KiB=max(0,rss-before),payload=by,err=err,raw_trace_ns=traces))
  print(name,method,B,'init',round(sec0,4),'cache MiB',round(by/2**20,4),
        'online CPU ms',round(out[-1]['cpu_ms'],4),'wall ms',round(out[-1]['wall_ms'],4),'replay err',err,flush=True)
 stem.with_suffix('.json').write_text(json.dumps(out))
if __name__=='__main__':main(*sys.argv[1:])

