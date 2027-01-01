from pathlib import Path
import csv,math
import numpy as np
n=65536; K=2*2*7*32
with open('out/exhaustive.csv') as f:t=list(csv.DictReader(f))
assert len(t)==K//2
def kl(x,p):
 if x==p:return 0.
 if p==0 or p==1:return math.inf
 return (x*math.log(x/p) if x else 0)+((1-x)*math.log((1-x)/(1-p)) if x!=1 else 0)
def ci(x):
 def search(a,b):
  for _ in range(62):
   m=(a+b)/2
   if n*kl(x,m)>math.log(2*K/.05):b=m
   else:a=m
  return b
 return search(x,0.),search(x,1.)
lines=Path('out/test.txt').read_text().splitlines()[1:]
arr=np.memmap('out/test.bin',dtype='<f4',mode='r',shape=(n,len(lines),2,32))
winners={}
print('# Precision check for the 80% crossing')
print('\nThe main report uses a simultaneous Hoeffding band. This supplementary check inverts the bounded-observation Chernoff inequality with binary relative entropy, the same family definition and 95% simultaneous coverage within this check. Weights from randomized tie decisions lie in [0,1]. The estimates themselves have not changed. All budgets up to the crossing are checked.')
print('\n| Scenario | Groups | Candidates/group | B80 | KL interval | Power at B80 - 1 | Power at B80 |')
print('|---|---|---|---|---|---|---|')
for s in ('A','B'):
 for g in (1,2,4,8,16,32,64):
  key=64 if s=='A' or g<=4 else 4
  z=lines.index(f'{key} {g} {64//g} {min(key,g)}')
  v=arr[:,z,:,:].mean(axis=0,dtype=np.float64)
  cur=[a for a in t if a['scenario']==s and int(a['groups'])==g]
  assert all(abs(float(a['power'])-v[0,i])<1e-12 and abs(float(a['control'])-v[1,i])<1e-12 for i,a in enumerate(cur))
  def first(y):return next((k+1 for k,x in enumerate(y) if x>=.8),33)
  def show(k):return str(k) if k<=32 else '>32'
  lo,hi=np.array([ci(x) for x in v[0]]).T
  b=first(v[0]);l=first(hi);u=first(lo)
  def rate(i):
   return ('%.3f [%.3f, %.3f]'%(v[0,i-1]*100,lo[i-1]*100,hi[i-1]*100)) if i<=32 and b<=32 else 'n/a'
  print('|',s,'|',g,'|',64//g,'|',show(b),'|',show(l),'to',show(u),'|',rate(b-1),'|',rate(b),'|')
print('\nPercentages and simultaneous limits shown to three decimals. B80 is a crossing of the estimated fixed-budget curve, not a stop/continue rule.')
