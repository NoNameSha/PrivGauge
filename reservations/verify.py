"""Verify decisions and produce fixed-budget estimates from held-out trials."""
import json
import numpy as np
from multi import tasks, writecsv
from pilot import NI, NE, names, menu, lcb
from scipy.stats import t
from eligibility import check_row, crossing
# Always publish the denominator, including unreserved and censored cases.
audit=[]
for key in tasks:
 cfg=json.load(open('lock-'+key+'.json'))
 obs=json.load(open('held-'+key+'.json'))['obs']
 for name in names:
  sel=cfg[name]['selected']
  d=obs.get(name+'-d')
  state=check_row(sel,d)
  audit.append(dict(task=key,method=name,status=state,reservation=sel[0] if sel else None,
                    B80=d['B80'] if d else None,estimate_k=obs[name+'-e']['k']))
writecsv('eligibility',audit)
if any(r['status']=='unreserved' for r in audit):
 print('No complete set of reservations. See eligibility.csv and held files. Aggregate contrasts omitted.')
 raise SystemExit(0)
rows=[];pairs=[]
for key in tasks:
 cfg=json.load(open('lock-'+key+'.json'));out=json.load(open('held-'+key+'.json'));obs=out['obs']
 assert cfg['key']==out['key']==key and cfg['N']==NI and out['N']==NE
 M=2*16*len(menu(key));assert M==cfg['mult']
 for name in names:
  d=obs[name+'-d'];e=obs[name+'-e']
  candidates=[v for v in cfg['plans'] if v['name']==name]
  assert [v['k'] for v in candidates]==menu(key)
  win=min((B,v['k'],p,lcb(p,NI,M)) for v in candidates for B,p in enumerate(v['pwr'],1) if lcb(p,NI,M)>=.8)
  assert list(win)==cfg[name]['selected'] and d['B']==win[0] and d['k']==win[1] and win[3]==d['Lpilot']
  global_m=2*16*sum(len(menu(task)) for task in tasks)
  strict_win=min(((B,v['k'],p,lcb(p,NI,global_m)) for v in candidates for B,p in enumerate(v['pwr'],1) if lcb(p,NI,global_m)>=.8),default=None)
  assert (list(strict_win) if strict_win else None)==cfg[name]['global_kl']
  assert d['B80']==crossing(d['allpower'])
  assert d['p']==d['allpower'][d['B']-1] and d['fp']==d['allcontrol'][d['B']-1]
  assert e['k']==max(candidates,key=lambda v:(v['eps'],-v['k']))['k']
  assert -1e-9<=e['L']+e['sf']-1<=.10*(1-e['cov'])+1e-9
  assert e['L']+e['sf']-1>=.02*(1-e['cov'])-1e-9
  rows.append(dict(task=key,method=name,k=d['k'],B=d['B'],pilot=d['ppilot'],pilot_LCB=d['Lpilot'],pilot_LCB_global=lcb(win[2],NI,global_m),power=d['p'],power_LCB=d['lcb'],fpr=d['fp'],B80=d['B80'],power6=d['p6'],fpr6=d['fp6'],est_k=e['k'],bound=e['L'],shortfall=e['sf'],coverage=e['cov'],coverage_LCB=e['covLCB'],power_LCB42=lcb(d['p'],NE,42),control_UCB42=1-lcb(1.-d['fp'],NE,42),coverage_LCB42=lcb(e['cov'],NE,42)))
 z=t.isf(.05/28,NE-1)
 pairs.append(dict(task=key,deltaL=obs['paired_meanDiff'],loL=obs['paired_meanDiff']-z*obs['paired_se'],hiL=obs['paired_meanDiff']+z*obs['paired_se'],deltaSF=obs['paired_sfDiff'],loSF=obs['paired_sfDiff']-z*obs['paired_sfSE'],hiSF=obs['paired_sfDiff']+z*obs['paired_sfSE']))
writecsv('summary',rows);writecsv('change',pairs)
for r in rows:
 print(r['task'],r['method'],r['k'],r['B'],*[f"{100*r[f]:.2f}" for f in ['pilot_LCB','power','power_LCB','fpr']],r['B80'],r['est_k'],*[f"{r[f]:.5f}" for f in ['bound','shortfall','coverage']],*[f"{100*r[f]:.2f}" for f in ['power6','fpr6']])
print('paired simultaneous approximate intervals')
for r in pairs:
 print(r['task'],*[f'{x:.5f}' for x in list(r.values())[1:]])
for nm in names:
 subset=[v for v in rows if v['method']==nm]
 print(nm,'sumB',sum(v['B'] for v in subset),'meanB',np.mean([v['B'] for v in subset]),'sumB80',(sum(v['B80'] for v in subset) if all(v['B80'] is not None for v in subset) else None))
 print('averages',[(f,round(np.mean([v[f] for v in subset]),6)) for f in ('power','fpr','power6','fpr6','bound','shortfall','coverage')])
 print('minimums',[(f,round(min(v[f] for v in subset),6)) for f in ('pilot_LCB','pilot_LCB_global','power','power_LCB','power_LCB42','coverage','coverage_LCB','coverage_LCB42')])
print('verified')
