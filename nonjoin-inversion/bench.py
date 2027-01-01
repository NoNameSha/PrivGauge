"""Measure one score in an isolated process. The six-call turn includes setup."""
import os,sys,time,json,gc
import numpy as np
from pathlib import Path
import ctypes as c
from scipy.special import expit
from scipy.stats import binom

def adaptive_cutoffs(n, eps):
    trials=np.arange(n+1)
    p=expit(eps)
    c=binom.isf(0.05,trials,p).astype(np.int32)
    tail=binom.sf(c,trials,p)
    tie=np.clip((0.05-tail)/binom.pmf(c,trials,p),0,1)
    assert np.all(np.isfinite(tie)) and np.max(tail)<=0.05+1e-10
    return c,np.ascontiguousarray(tie,np.float64)
clock=time.perf_counter_ns
cpu=time.process_time_ns
def resident():
 return int(next(l.split()[1] for l in Path('/proc/self/smaps_rollup').read_text().splitlines() if l.startswith('Rss:')))
def buffer(x):return c.c_void_p(x.ctypes.data)
N=21
task,method=sys.argv[1:3]
cfg=json.loads(Path(f'timing/{task}.json').read_text())
mode={'WN':0,'Nested':1,'Adaptive':2}[method]
paired=cfg['paired']
k,g,s=cfg['k'],cfg['g'],cfg['bins']
st=cfg['seed']
bs=cfg['budgets']
target=cfg['methods'].index(method)
lib=c.CDLL('./paired.so' if paired else './invert.so')
lib.prepare.argtypes=[c.c_int]*4+[c.c_char_p]
lib.prepare.restype=None
lib.invert.argtypes=[c.c_int,c.c_uint64]+[c.c_void_p]*5+[c.c_int]
lib.invert.restype=c.c_double
grid=Path('timing/'+task+('-WN' if not mode else '')+'.cache')
raw=grid.stat().st_size
build=sum(json.loads(Path(f'timing/{task}-WN.build').read_text())) if mode==0 else 0.
if mode==2:dummy=adaptive_cutoffs(7,.4)
libc=c.CDLL(None)
resident()
gc.collect();getattr(libc,"malloc_trim",lambda _:None)(0)
init=resident()
out=[]
for B in (6,2,16):
 if B==6 or mode==2:
  wall=clock();cpu0=cpu()
  if B==6:lib.prepare(mode,k,g,s,os.fsencode(grid))
  if mode==2:
   cc,tt=map(np.stack,zip(*(adaptive_cutoffs(B*g*k,h/100) for h in range(2,111,2))))
   assert cc.shape==tt.shape==(55,B*g*k+1)
   assert cc.dtype==np.int32 and tt.dtype==np.float64 and cc.flags.c_contiguous and tt.flags.c_contiguous
  else:
   cc=np.zeros(1,np.int32);tt=np.zeros(1)
  cpu_s=(cpu()-cpu0)/1.e9;wall_s=(clock()-wall)/1.e9
 if B==6:
  gc.collect();getattr(libc,"malloc_trim",lambda _:None)(0)
  delta=(resident()-init)/1024
  z=np.load('timing/'+task+'.npz');x=z['x'];y=z['y'];refs=z['rates']
  assert x.flags.c_contiguous and y.flags.c_contiguous
  assert x.shape==(22,16,g,k) and y.shape==(22,16,g)
  assert x.dtype==np.uint8 and y.dtype==np.int64
 by=raw+(55*((k+2)**2+(k+1))*8 if mode==1 else cc.nbytes+tt.nbytes if mode==2 else 0)
 scores=np.empty(55,np.float64)
 def one(i,prefix=0):
  return lib.invert(B,st+i,buffer(y[i]),buffer(x[i]),buffer(cc),buffer(tt),buffer(scores),prefix)
 err=0.
 for j,i in enumerate((0,2) if cfg["source"]=="archive" else ()):
  lb=one(i,1)
  err=max(err,float(np.abs(scores-refs[:,j,bs.index(B),target]).max()))
  assert err<1.e-9,(task,method,B,err,scores[:10],refs[:10,j,bs.index(B),target])
 one(0)
 traces=[]
 for i in range(1,N+1):
  z0=clock();z1=cpu()
  lb=one(i)
  cns=cpu()-z1;ns=clock()-z0
  assert 0<=lb<=1.1000001 and abs(lb-.02*np.minimum.accumulate(scores).sum())<1.e-10
  traces.append((int(ns),int(cns)))
 vals=np.array(traces)*1e-6
 mc,mw=float(np.median(vals[:,1])),float(np.median(vals[:,0]))
 out.append(dict(plan=task,method=method,B=B,g=g,k=k,trials=N,build_cpu=build,init_s=wall_s,init_cpu=cpu_s,wall_ms=mw,cpu_ms=mc,init6_rss_delta_MiB=delta,payload=by,rawbytes=raw,source=cfg["source"],err=err if refs.size else None,trace_ns=traces))
 print(task,method,B,'buildCPU',round(build,4),'initCPU',round(cpu_s,6),'cache MiB',round(by/2**20,4),'resident MiB',delta,'CPU ms',round(mc,4),'wall ms',round(mw,4),'archive comparison',err if refs.size else 'not applicable',flush=True)
Path(f'timing/{task}-{method}.json').write_text(json.dumps(out))
