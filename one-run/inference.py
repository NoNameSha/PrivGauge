import csv,math,json
from pathlib import Path
import numpy as np
from scipy.special import rel_entr
from scipy.stats import norm
from aggregate import tasks,order
rows=list(csv.DictReader(open('summary.csv')))
N=4096
A={m:{a['task']:a for a in rows if a['method']==m} for m in order}
P={}
for f in Path('hold').glob('*.json'):
 d=json.load(open(f));assert d['n']==N
 for l,v in d['metrics'].items():
  m,b,fac=l.split(':');b=int(b)
  if b<=16 and fac=='1':P[(d['key'],m,b)]=v[0]
for f in Path('long').glob('*.json'):
 for b,m,fac,p,k,r in json.load(open(f)):
  task=f.stem.split('-')[0]
  if fac==1:P[(task,m,b)]=p
def above(p,t,n=35):
 return p>t and N*(rel_entr(p,t)+rel_entr(1-p,1-t))>math.log(n/.05)
print('power cells',len(P))
intervals={}
for key in tasks:
 ret=[]
 for m in order:
  rates=[(b,v)for (t,j,b),v in P.items()if t==key and j==m];rates.sort()
  lo=min([b for b,v in rates if not above(1-v,.2,2*len(P))]or [len(rates)+1])
  hi=min([b for b,v in rates if above(v,.8,2*len(P))]or [999])
  assert len(rates)==max(b for b,v in rates)
  est=next((str(b)for b,v in rates if v>=.8),'>'+str(len(rates)))
  assert est==A[m][key]['B80']
  intervals[(key,m)]=(lo,hi if hi!=999 else 'open')
  ret.append(est+'['+str(lo)+','+str(hi if hi!=999 else '-')+']')
 print(key,' '.join(ret))
for m in order:
 cols=list(A[m].values())
 def mean(f):return np.mean([float(r[f]) for r in cols])
 def se(f):return math.sqrt(sum(float(r[f])**2 for r in cols))/len(cols)
 med=np.median([float(b['B80']) if not b['B80'].startswith('>') else np.inf for b in cols])
 label='censored' if any(r['B80'].startswith('>') and int(r['B80'][1:])<med for r in cols) else '%.0f'%med
 print(m,'min cover %.2f, %d ctrl above; mean P %.3f +/- %.3f; F %.3f; L %.5f +/- %.5f; medB %s'%(100*min(float(b['cover']) for b in cols),sum(above(float(b['fpr6']),.05)for b in cols),100*mean('power6'),196*se('power6_SE'),100*mean('fpr6'),mean('meanL'),1.96*se('L_SE'),label))
 if m!='PrivGauge':
  pg=list(A['PrivGauge'].values())
  for v in ['power6','meanL']:
   diff=[float(a[v])-float(b[v])for a,b in zip(pg,cols)]
   print(v,'min %.5f mean %.5f relative %.3f%%'%(min(diff),np.mean(diff),100*np.mean(diff)/mean(v)))
  
if Path('matched.csv').exists():
 for m in order[1:]:
  diffs=[]
  for key in tasks:
   k=A['PrivGauge'][key]['k_detect']
   j=json.load(open(f'matched/{key}-{k}.json'))
   diffs.append([*j['dDiff'][m],*j['eDiff'][m]])
  a,b,d,e=np.array(diffs).T; f=norm.ppf(1.-.05/112)
  print('same width PG-',m,'paired mean %.5f %.5f positive simultaneous contrasts %d %d'%(a.mean(),d.mean(),np.sum(a-f*b>0),np.sum(d-f*e>0)))
with open('intervals.csv','w')as fh:
 w=csv.writer(fh);w.writerow(['query','method','B80','simul_lower','simul_upper'])
 for (t,m),(l,h) in intervals.items():w.writerow([t,m,A[m][t]['B80'],l,h])
with open('curve.csv','w')as fh:
 w=csv.writer(fh);w.writerow(['query','method','B','power'])
 for (t,m,b),p in sorted(P.items()):w.writerow([t,m,b,p])

with open("repeats.csv","w") as fh:
 w=csv.writer(fh)
 w.writerow(["query","contrast_vs_Adaptive","difference","lower","upper"])
 for key in ("retail_distinct","click_distinct"):
  data=json.loads(Path("matched/"+key+"-6.json").read_text())
  for label,field in [("power","dDiff"),("mean_bound","eDiff")]:
   avg,se=data[field]["Adaptive"]
   width=norm.ppf(1-.05/8)*se
   w.writerow([key,label,avg,avg-width,avg+width])

