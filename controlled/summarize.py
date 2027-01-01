"""Summarize paired trials and compare the prespecified candidate plans."""
import numpy as np
from metrics import metrics, pair, v, names
scores={}
for name in names:
    z=metrics(name)
    if z is None: print('pending',name);continue
    l,r,c,f=z
    a=1 if name.startswith('hv') else 0
    scores[name]=l
    if name in ('ct6g8','sm6g8','hv6g8','di6g8','sq6g8','tiny2g8','new6g8'):
        for h in range(3):
            L=l[h,128:];R=r[h,128:];C=c[h,128:]
            print(name,h,'FitHi',round((f[h,128:]==2).mean(),3),'PrivGauge fix/fit/true',v(L[:,:,a].mean(0)),'A',v(L[:,:,2].mean(0)),'delta',pair(L[:,1,a]-L[:,1,2]),'coverage',v(C[:,1].mean(0)),'R',v(R[:,1].mean(0)))
            if not name.startswith(('di','hv')):
                print('full vs N known',v(L[:,2,:2].mean(0)),pair(L[:,2,0]-L[:,2,1]),'fit',v(L[:,1,:2].mean(0)),pair(L[:,1,0]-L[:,1,1]))
    if name.startswith(('ct','tiny')):
        for b in [2,6,16]:
            ll,rr,cc,ff=metrics(name,b)
            print('scale',name,b,'R at nominal W/N/A',v(rr[0,128:,2,:].mean(0)),'L',v(ll[0,128:,2,:].mean(0)),'paired LP-N',pair(ll[0,128:,2,0]-ll[0,128:,2,1]))
for op in ['ct','sm','hv','di']:
    choices=[]
    options=[op+str(k)+'g8' for k in [2,4,6]]
    if op=='di':options.append('new6g8')
    for name in options:
        if name not in scores:continue
        for s in ([1] if op=='hv' else [0] if name.startswith('di') else [0,1]):
            l=scores[name][:,:,1,s]
            pilot=l[[0,2],:128].mean()
            evals=l[:,128:].mean(1)
            choices.append((pilot,name+'WN' if s==0 else name+'N',evals))
    if not choices: continue
    best=max(choices,key=lambda a:a[0])
    print('select',op,best[1],'pilot',round(best[0],4),'heldout',v(best[2]),'expost',v(np.max([z[2] for z in choices],axis=0)),'A same',v(scores[best[1].split('g')[0]+'g8'][:,128:,1,2].mean(1)))
    for p,n,a in choices:print('candidate',n,round(p,4),v(a))
if len(scores)==len(names):print('complete')
