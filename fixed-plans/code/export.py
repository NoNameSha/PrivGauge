"""Combine cold setup, resident scoring and payload measurements by plan."""
from pathlib import Path
from plansjoin import TASKS
import json, numpy as np,pandas as pd
D=Path('tables')
order=TASKS[:3]+[a+b for b in ['D','S2','S3','C'] for a in ['Retail','Beijing','Click','Chicago'] if a+b in TASKS]
assert len(set(order))==len(order)==17
names={'Retail':'Retail','Click':'Clickstream','Beijing':'Beijing','Chicago':'Chicago'}
ds=lambda t: next(n for k,n in names.items() if t.startswith(k))
family=lambda t: 'COUNT' if '_' in t else t.replace('Click','').replace('Retail','').replace('Beijing','').replace('Chicago','')
def timing():
 allrows=[]
 for t in order:
  f=family(t)
  a='Nested' if f=='COUNT' else 'WN'
  ms=list(dict.fromkeys([a,'Nested','Adaptive']))
  for m in ms:
   rows=json.loads(Path(f'timing/{t}-{m}.json').read_text())
   assert [r['B'] for r in rows]==[2,6,16] and all(r['trials']==len(r['raw_trace_ns'])==21 and r['err']<1e-9 for r in rows)
   build=0.
   if m=='WN':
    for h in range(2,111,2):
     fp,=Path('timing').glob(f'{t}_{h:03}.*.tsv')
     per=[x.split('\t') for x in fp.read_text().splitlines() if x.startswith('WN\t')]
     assert per and all(abs(float(x[1])-h/100)<1e-10 for x in per)
     build+=sum(int(x[-1]) for x in per)*1e-9
   for r in rows:
    assert r['method']==m and r['plan']==t
    x=np.asarray(r.pop('raw_trace_ns'))*1e-6
    assert abs(np.median(x[:,0])-r['wall_ms'])<1.e-9
    r.update(extra_cpu_s=build,setup_s=build+r['init_cpu'],complete_cpu_s=build+r['init_cpu']+r['cpu_ms']*.001,MiB=r['payload']/2**20,q1_ms=np.quantile(x[:,0],.25),q3_ms=np.quantile(x[:,0],.75))
    allrows.append(r)
 assert len(allrows)==144
 pd.DataFrame(allrows).to_csv(D/'costs.csv',index=False,float_format='%.12g')

if __name__=='__main__': timing()
