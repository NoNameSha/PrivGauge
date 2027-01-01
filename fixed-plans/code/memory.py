"""Measure memory after loading just one plan for a six-call inversion in a fresh process."""
import os,sys,json,ctypes as c,time,gc
from pathlib import Path
import numpy as np
import pandas as pd
from grid_study import adaptive_cutoffs
def rss():
 return int(next(l.split()[1] for l in Path('/proc/self/smaps_rollup').read_text().splitlines() if l.startswith('Rss:')))
def one(t,m):
 f=json.loads(Path('plans/'+t+'.json').read_text())
 k,g,s=f['k'],f['g'],f['delta']
 lib=c.CDLL('code/invert.so')
 lib.prepare.argtypes=[c.c_int]*3+[c.c_double,c.c_char_p]
 lib.prepare.restype=None
 mode={'WN':0,'Nested':1,'Adaptive':2}[m]
 grid=Path('timing')/f'{t}-{m}.cache'
 # Warm up the binomial library (only eight entries) and RSS reader outside measurement.
 if mode==2: dummy=adaptive_cutoffs(7,.4)
 rss()
 gc.collect();libc=c.CDLL(None);libc.malloc_trim(0)
 init=rss(); wall=time.perf_counter_ns();cpu=time.process_time_ns()
 lib.prepare(mode,k,g,s,os.fsencode(grid))
 if mode==2:
  cc,tt=map(np.stack,zip(*(adaptive_cutoffs(6*g*k,h/100) for h in range(2,111,2))))
  assert cc.shape==tt.shape==(55,6*g*k+1)
 cpu=(time.process_time_ns()-cpu)/1.e9
 wall=(time.perf_counter_ns()-wall)/1.e9
 gc.collect();libc.malloc_trim(0)
 end=rss()
 print(t,m,init,end,(end-init)/1024,cpu,wall,sep=',')
def summary():
 f=pd.read_csv('tables/rss.csv')
 z=pd.read_csv('tables/costs.csv').query('B==6').merge(f,on=['plan','method'],validate='one_to_one')
 assert len(z)==48
 z['method']=np.where((z.method=='Nested')&(z.k==128),'Nested-count',np.where(z.method=='Nested','Nested-mixed',z.method))
 z['load_wall']=z['ready_wall_s']+z['wall_ms']*.001
 print(z.groupby('method').agg({'extra_cpu_s':['min','max'],'complete_cpu_s':['min','max'],'MiB':['min','max'],'rss_delta_MiB':['min','max'],'load_wall':['min','max'],'wall_ms':['min','max']}).round(6).to_string())
 print(z.sort_values('rss_delta_MiB',ascending=False)[['plan','method','MiB','rss_delta_MiB','load_wall']].head(6).to_string(index=False))
if __name__=='__main__':
 if len(sys.argv)==1:summary()
 else:one(*sys.argv[1:])

