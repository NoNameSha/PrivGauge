"""Pilot objective, paired endpoint, shortfall and coverage at a fixed plan."""
import numpy as np
from pathlib import Path
from scipy.stats import t
def metrics(name,budget=6):
    files=[Path('outputs')/f'{name}-{h}.npz' for h in range(2,111,2)]
    if not all(f.exists() for f in files):return
    series=[]
    for f in files:
        with np.load(f) as z:
            r=z['r']
            fit=z['fit']
            i=[2,6,16].index(budget) if r.shape[2]==3 else 0
            assert r.shape[0:2]==(3,640) and r.shape[-2:]==(3,3)
            assert np.isfinite(r).all()
            if series:assert np.array_equal(fit,last)
            last=fit
            series.append(r[:,:,i])
    surv=np.minimum.accumulate(np.stack(series),axis=0)
    theta=np.array([1,.8,2/3])[:,None,None,None]
    prob=surv[[50,40,33],np.arange(3)]
    coverage=1-prob
    L=.02*surv.sum(axis=0)
    gap=np.maximum(theta-np.arange(55)[:,None,None,None,None]*.02,0.)
    R=theta-(surv*np.minimum(gap,.02)).sum(axis=0)
    assert R.min()>-1.e-12 and np.min(R+L-theta)>-1e-9 and np.all(R+L-theta<=(1.10-theta)*prob+1e-9)
    return L,R,coverage,last[:,:,i]
def pair(d):
    half=t.isf(.05/(2*100),511)*d.std(ddof=1)/np.sqrt(512)
    return '%.4f[%.4f,%.4f]'%(d.mean(),d.mean()-half,d.mean()+half)
def v(a):return ','.join('%.4f'%x for x in a)
names=['ct2g8','ct4g8','ct6g8','ct6g4','sm2g8','sm4g8','sm6g8','hv2g8','hv4g8','hv6g8','di2g8','di4g8','di6g8','new6g8','tiny2g8','sq6g8']
