import csv, math, itertools
import numpy as np
from collections import Counter
from pathlib import Path
def read(name):
 with open('out/'+name+'.csv') as f: return list(csv.DictReader(f))
def pct(p):return '%.2f'%(100*p)
def i80(v):
 ii=np.where(v>=.8)[0];return 1+int(ii[0]) if len(ii) else 33
def fmt(x):return str(x) if x<=32 else '>32'
select=read('selection')
scan=read('independent_pilot_scan')
gs=[1,2,4,8,16,32,64]
assert len(select)==256 and len(scan)==448
for x in select:
 assert int(x['G'])*int(x['k'])==64 and int(x['seed'])==710000+2*(int(x['trial'])-1)+(x['scenario']=='B')
for s in 'AB':
 for mode in ['default','full']:
  chosen=[r for r in select if r['grid']==mode and r['scenario']==s]
  assert sorted(int(r['trial']) for r in chosen)==list(range(1,65))
  t=next(x for x in chosen if x['trial']=='1')
  assert t['brute_match']=='yes'
  grid=[64,32,8] if mode=='default' else gs
  j=min((int(x['calls']),int(x['width'])) for x in scan if x['scenario']==s and int(x['width']) in grid and int(x['eligible']))
  assert (int(t['planned_B']),int(t['k']))==j
source=Path("out/test.txt").read_text().splitlines()
n,np_,B,N,R,start,done=map(int,source[0].split())
assert (n,np_,B,N,R,start,done)==(65536,11,32,51200,64,700000,n*np_*B*2)
arr=np.memmap('out/test.bin',dtype=np.float32,mode='r',shape=(n,np_,2,B))
assert arr.size*4==Path("out/test.bin").stat().st_size
assert arr.min()>=0 and arr.max()<=1
means=arr.mean(axis=0,dtype=np.float64)
lookup={}
for j,line in enumerate(source[1:]):
 q,g,k,m=map(int,line.split())
 assert 64==g*k and m==min(q,g)
 lookup['A' if q==64 else 'B',g]=j
for g in [1,2,4]:lookup['B',g]=lookup['A',g]
D=(math.log(2*2*2*7*32/.05)/(2*n))**.5
with open('out/exhaustive.csv','w') as f:
 w=csv.writer(f);w.writerow(['scenario','groups','width','calls','power','control'])
 for s,g in sorted(lookup):
  i=lookup[s,g]
  for b in range(B):
   w.writerow([s,g,64//g,b+1,*means[i,:,b]])
out=[]
def report(*a):
 z=' '.join(map(str,a));out.append(z);print(z)
report('# PrivGauge fixed-allocation synthetic experiment')
report()
report('Fresh evaluation with',n,'independent blocks per arm. One Nested scorer, 64 candidate slots, 51,200 total rows, target epsilon 0.5, level 0.05. All 128 outputs have the same scale within an arm. The simulation shares inclusion bits and group noise across designs. Keys with no candidates contribute no score. A allows all keys. B allows four large and 64 small keys. Every remaining large key is fixed in B. The eligibility mask is provided in advance.')
report()
report('## Exhaustive held-out comparison')
report('Every plan divides all 64 slots evenly and uses the largest eligible groups first. A different allocation within the same size class is exchangeable. Intervals use simultaneous 95% Hoeffding bounds over 2 scenarios, 7 allocations, 32 budgets and 2 arms. Half-width',pct(D),'percentage points. The first crossing refers to separate fixed-budget tests. No online stopping rule is used.')
report()
report('| Scenario | Groups | Candidates per group | Power at 6 (%) | Control rejection at 6 (%) | B80 | B80 interval | Power at B80 (%) |')
report('|---|---|---|---|---|---|---|---|')
for s in 'AB':
 for g in gs:
  p,c=means[lookup[s,g]]
  b=i80(p)
  report('|',s,'|',g,'|',64//g,'|',pct(p[5]),'|',pct(c[5]),'|',fmt(b),'|',fmt(i80(p+D)),'to',fmt(i80(p-D)),'|',pct(p[b-1]) if b<=B else 'NA','|')
report()
for s in 'AB':
 m={g:means[lookup[s,g],0] for g in gs}
 top=max(gs,key=lambda g:m[g][5])
 best=min(i80(m[g]) for g in gs)
 winners=[g for g in gs if i80(m[g])==best]
 second=sorted(gs,key=lambda g:-m[g][5])[1]
 delta=m[top][5]-m[second][5]
 report('## Scenario',s)
 report('Best six-call allocation G =',top,'and runner-up G =',second,'with margin',pct(delta),'pp, simultaneous interval ['+pct(delta-2*D)+', '+pct(delta+2*D)+']. Minimum observed B80 is',best,'attained at G =',winners)
 report()
 for mode in ['default','full']:
  cs=[x for x in select if x['scenario']==s and x['grid']==mode]
  z=next(x for x in cs if x['trial']=='1')
  g,b=int(z['G']),int(z['planned_B'])
  scores=m[g];t=i80(scores)
  report(mode,'grid. Selection counts (groups, planned calls):',dict(Counter((int(x['G']),int(x['planned_B'])) for x in cs)))
  report('First frozen plan, G =',g,', k =',64//g,', power at six calls',pct(scores[5]),'%, empirical B80',fmt(t),', power before and at B80',pct(scores[t-2]),pct(scores[t-1]),'%, planned budget',b,', power there',pct(scores[b-1]),'%. Six-call regret',pct(m[top][5]-scores[5]),'pp, B80 regret',t-best,'calls.')
  report()
 diff=m[top][5]-m[8][5]
 report('Full-grid best vs 8 x 8, six calls:',pct(diff),'pp, simultaneous interval ['+pct(diff-2*D)+', '+pct(diff+2*D)+'].')
 report()
report('## Checks')
report('The unpruned exhaustive pilot search agrees with the staged planner on each primary run in both grids. The planner has 512 simulated pilots per feasible plan, independent of the held-out draws. The confidence rule retains the original multiplier of 2560. The main random seeds are 710000 and 710001. Repetitions change only pilot seeds. The count benchmark and this synthetic driver use the same scoring and selection functions. The reference scan skips widths exceeding the row quota. The default grid provides widths 64, 32, and 8 at this quota. The full grid adds 1, 2, 4, and 16. The oracle uses the held-out data, never the other way round.')
report('This comparison concerns equal-width leading-group designs only. It does not optimize arbitrary unequal splits. The measured six-call performance evaluates the plan even if the conservative planning budget differs from six.')
Path('INDEX.md').write_text('\n'.join(out)+'\n')
