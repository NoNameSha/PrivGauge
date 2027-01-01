import os
from metacheck import Check
import base,math,sys,glob,json
import numpy as np
from scipy.stats import binom
from scipy.special import expit
from pathlib import Path
from functools import lru_cache
import onerun as oa
from fdp import reject_fd
from paabt import v_sophiscated
from multiprocessing import Pool
def check(z):
 m,n,r,h=z;eta=h/100
 if m=='Xiang':
  crit=base.cuts[r-1,0] if h==50 else base.gr[h//2-1,r-1,0]
  delta=0.
  for c in (int(crit),int(crit)-1):
   if not 0<=c<=r:continue
   v=oa.p_value(oa.eps_delta(eta,0.),r-c,r,n)
   delta=max(delta,abs(v-binom.sf(c-1,r,expit(eta))))
   assert (v<.05)==(c>=crit),(m,n,r,h,crit,c,v)
  return float(delta)
 if m=='fDP':
  crit=base.cuts[r-1,1] if h==50 else base.gr[h//2-1,r-1,1]
  for c in (int(crit),int(crit)-1):
   if 0<=c<=r:
    assert reject_fd(n,c,r,eta)==(c>=crit),(m,n,r,h,c)
    a=math.exp(eta)
    success=Check().audit_rh_with_cap(lambda u:max(u/a,1.-a*(1.-u)),n,c,r)
    assert (not success)==(c>=crit),(m,n,r,h,c,success)
  return 0.
 if m=='PAABT':
  assert n==r
  crit=base.cuts[r-1,0] if h==50 else base.gr[h//2-1,r-1,0]
  q=expit(-eta)
  assert n-round(n*(q-v_sophiscated(n,q,.95)))+1==crit
  return 0.
if __name__=='__main__':
 base.cuts=base.cutoff(np.arange(1,8*12*48+1),.5)
 save=base.cuts
 base.thresholds(1536);base.cuts=save
 z=set()
 for f in glob.glob('lock-*.json'):
  pp=json.load(open(f))['plans']
  for m in ['Xiang','fDP','PAABT']:
   for b,(_,k,r) in enumerate(pp[m],1):
    for h in (range(2,111,2) if b==17 else [50]):z.add((m,(6 if b==17 else b)*8*k,r,h))
 if Path('long-lock.json').exists():
  L=json.load(open('long-lock.json'))
  for a in L.values():
   for b,m,_,k,r in a:z.add((m,b*8*k,r,50))
 for matched in Path('matched').glob('*.json'):
  d=json.loads(matched.read_text());cfg=json.load(open('lock-'+d['key']+'.json'))['all'];k=d['k']
  for m in ['Xiang','fDP','PAABT']:
   for slot in ([5,16] if d['full'] else [5]):
    r,=[w[2]for w in cfg[m][slot::17] if w[1]==k]
    for h in (range(2,111,2) if slot==16 else [50]):z.add((m,48*k,r,h))
 print('checked cases', {m:len([a for a in z if a[0]==m]) for m in ['Xiang','fDP','PAABT']})
 with Pool(min(6, int(os.getenv("JOBS","2"))))as p:
  vals=p.map(check,sorted(z))
 print('max difference with author tail',max(vals))
 print('THRESHOLDS VERIFIED')

