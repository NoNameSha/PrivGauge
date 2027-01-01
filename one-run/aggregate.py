from pathlib import Path
import json, csv,sys, math
import numpy as np
from collections import defaultdict
order=['PrivGauge','Adaptive','Xiang','fDP','PAABT']
tasks=['retail_count','retail_sum','retail_distinct','retail_having','click_count','click_distinct','click_having']
def gather():
 allrows=[]
 for task in tasks:
  cfg=json.load(open('lock-'+task+'.json'))['plans']
  scores={}
  for f in Path('hold').glob(task+'-*.json'):
   s=json.load(open(f))
   assert s['key']==task and s['n']==4096
   for a,v in s['metrics'].items():
    m,b,fn=a.split(':');b=int(b);fn=int(fn);z=(m,b if b<17 else 0,fn)
    assert cfg[m][b-1][1]==s['k'] and z not in scores
    scores[z]=v
  assert len(scores)==165
  for f in Path('long').glob(task+'-*.json'):
   for b,m,fn,rate,k,r in json.load(open(f)):
    assert b>=17 and (m,b,fn) not in scores
    scores[m,b,fn]=[rate,math.sqrt(rate*(1-rate)/4095.)]
  for m in order:
   v=scores[m,0,1];p=scores[m,6,1];f=scores[m,6,2]
   B=max(b for a,b,c in scores if a==m)
   yy=[scores[m,b,1][0]for b in range(1,B+1)]
   ff=[scores[m,b,2][0]for b in range(1,B+1)]
   hit=next((i+1 for i,y in enumerate(yy) if y>=.8),None)
   kd,rd=cfg[m][5][1:];ke,re=cfg[m][-1][1:]
   out=dict(task=task,method=m,k_detect=kd,r_detect=rd,k_estimate=ke,r_estimate=re,power6=p[0],power6_SE=p[1],fpr6=f[0],fpr6_SE=f[1],B80=hit or '>'+str(B),meanL=v[0],L_SE=v[1],cover=v[2],power6_rand=(p[2] if len(p)>2 else ''),fpr6_rand=(f[2] if len(f)>2 else ''),meanL_rand=(v[3] if len(v)>3 else ''),maxPower=max(yy),prePower=yy[hit-2] if hit and hit>1 else None,atPower=yy[hit-1] if hit else None)
   allrows.append(out)
   for b in range(1,B+1):
    assert 0<=scores[m,b,1][0]<=1 and 0<=scores[m,b,2][0]<=1
 print('Task    method   kD kE   P6   F6   B80    L6  Cover  PreP  CrossP  MaxP')
 for a in allrows:
  print('%-15s %-9s %2d %2d %5.2f %4.2f %3s %.4f %6.2f %5.2f %5.2f %5.2f'%(a['task'],a['method'],a['k_detect'],a['k_estimate'],100*a['power6'],100*a['fpr6'],a['B80'],a['meanL'],100*a['cover'],100*(a['prePower']or 0),100*(a['atPower']or 0),100*a['maxPower']))
 for m in order:
  S=[r for r in allrows if r['method']==m]
  print(m,' '.join('%s=%.5f'%(v,np.mean([a[v] for a in S])) for v in ['power6','fpr6','meanL','cover']+(['power6_rand','fpr6_rand','meanL_rand'] if m in ('Xiang','PAABT') else [])))
 with open('summary.csv','w')as f:
  w=csv.DictWriter(f,fieldnames=list(allrows[0]));w.writeheader();w.writerows(allrows)
if __name__=='__main__':gather()

