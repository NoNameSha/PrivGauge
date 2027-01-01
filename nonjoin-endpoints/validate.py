from native_service import *
from scipy.stats import binom
import pandas as pd
x=pd.read_csv("results.csv")
r=pd.concat([pd.read_csv("recheck-"+k+".csv") for k in tasks])
assert len(r)==22 and r.N.min()==2048
r.to_csv('validation.csv',index=False)
print('Recheck: number of positive lower limits after 22-way Bonferroni adjustment:',sum(r.low>0))
print('Selected plans')
# Preserve each method's independent decisions before checking the published comparison.
choices=[]
for k in tasks:
 d=pd.read_csv('pilot-'+k+'.csv'); e=pd.read_csv('estpilot-'+k+'.csv')
 for method in ('Adaptive','PrivGauge'):
  bp=d[d.method==method].sort_values(['B80','power6','power16','k'],ascending=[True,False,False,True]).iloc[0]
  ep=e[e.method==method].sort_values('L',ascending=False).iloc[0]
  choices.append(dict(task=k,method=method,detect_k=bp.k,detect_paired=bp.paired,
                      first=bp.B80 if bp.B80<=16 else None,estimate_k=ep.k,estimate_paired=ep.paired))
selected=pd.DataFrame(choices)
selected.to_csv('selected-plans.csv',index=False)
for k,rows in selected.groupby('task'):
 if (rows['first'].isna().any() or rows.detect_paired.any() or rows.estimate_paired.any()
     or len(set(rows.detect_k)|set(rows.estimate_k))!=1 or (k.endswith('distinct') and rows.detect_k.iloc[0]!=3)):
  raise SystemExit('Published matched contrast unavailable for '+k+'. See selected-plans.csv and results.csv.')
z=[]
for k in tasks:
 d=pd.read_csv('pilot-'+k+'.csv'); e=pd.read_csv('estpilot-'+k+'.csv')
 for score in ('Adaptive','PrivGauge'):
  b=d[d.method==score].sort_values(['B80','power6','power16','k'],ascending=[True,False,False,True]).iloc[0]
  a=e[e.method==score].sort_values('L',ascending=False).iloc[0]
  assert b.k==a.k and not b.paired and not a.paired
 m=x[x.task==k]
 def one(s):return m[m.method==s].iloc[0]
 pg=one('Nested') if k.split('_')[1]!='distinct' else m[(m.method=='Nested')&(m.design=='k3')].iloc[0]
 ada=m[(m.method=='Adaptive')&(m.design==pg.design)].iloc[0]
 be=one('BayE');pair=one('Pair'); lr=one('LR')
 assert pg.design=='k'+str(b.k)
 assert m.p6.between(0.,100.).all() and m.fp6.between(0.,100.).all()
 assert len(m)==(8 if k.endswith('distinct') else 5)
 if any(pd.isna(v.B80_even) for v in [pg,ada,be,lr,pair]) or pd.isna(pg.B80_any) or pd.isna(ada.B80_any):
  raise SystemExit('Observed target not reached for '+k+'. See results.csv. Savings left undefined.')
 assert pg.B80_any<=pg.B80_even<=16
 print(k,'B80-e',int(pg.B80_even),int(ada.B80_even),int(be.B80_even),int(lr.B80_even),int(pair.B80_even),'L advantage',round(pg.L6-ada.L6,5),round(pg.L6-pair.L6,5),round(pg.L6-be.L6,5),'savings',round(100*(1-pg.B80_even/be.B80_even),2),'S:',int(pg.B80_any),int(ada.B80_any))
 z.append(dict(task=k,delta_Adaptive=pg.L6-ada.L6,delta_Pair=pg.L6-pair.L6,delta_BayE=pg.L6-be.L6,powerGain6=pg.p6-ada.p6,savings_BayE=100*(1-pg.B80_even/be.B80_even),even=pg.B80_even,adaptive=ada.B80_even,all=pg.B80_any,adaptiveAll=ada.B80_any))
 assert np.allclose(m[m.method.isin(['BayE','LR','Pair'])].exactFP,[be.exactFP,lr.exactFP,5])
 for t in ('dpa','multi','est'):assert ('OK '+k) in Path(f'run-{t}-{k}.log').read_text()
 assert 'OK '+k in Path('check-lower-'+k+'.log').read_text()
zz=pd.DataFrame(z);print(zz.agg(['min','max']).round(5).to_string())
print('cheaper or equal',sum(zz.even<zz.adaptive),sum(zz.even==zz.adaptive),sum(zz['all']<zz.adaptiveAll))
zz.to_csv('validation-selected.csv',index=False)
print('control rates')
for k in ('retail_distinct','click_distinct'):
 for j in (3,6):
  con=pd.read_csv('confirm'+str(j)+'-'+k+'.csv').iloc[0];assert con.N==32768
  print(k,j,*[round(100*a,3)for a in [con.fp,con.lower,con.upper]])
print('validated')

