"""Six-report calibration using only previously archived OpenDP outputs.
No SQL service or new measurement is invoked. Group likelihoods are marginalized
over fresh fair masks for each of the two candidate scale guesses.
"""
import json, os, sys
from pathlib import Path
from math import comb
import numpy as np
import bound as lib
catalog = Path(os.environ["R3"])/"artifacts"
from hashlib import sha256
from scipy.stats import t
import time
N=1024
B=6
A=(.75,1.25)
joins=['Retail_product','Beijing_station','Click_date']
other=['retail_many','click_many','retail_having','click_having',
       'retail_repeat_paired','click_repeat_paired','retail_sum']
def cdf(x,s):
    return np.where(x<0,np.exp(x/s),-np.expm1(-(x+1)/s)+np.exp(-1/s))/(1+np.exp(-1/s))
def archive(task):
    if task in joins:
        root=Path(os.environ['FIXED']) if os.environ.get('FIXED') else Path(os.environ['PRIOR']).parents[1]/'selfjoin-epsilon/round-1'
        src=(root/'plans'/(task+'.json')).read_bytes()
        desc=json.loads(src)
        z=np.load(root/'inputs'/(task+'.npz'),allow_pickle=False)
        assert z['task']==task and z['epsilon']==1 and z['digest']==sha256(src).hexdigest()
        assert z['centered'] and z['scale']==desc['delta']
        x=z['X'][:N,:B]; y=z['Y'][:N,:B]; k=128
        plan=[]
        for group in desc['groups']:
            sizes,states,mult,C,rows=lib.gs.structure(group)
            plan.append((sizes,states,mult,C-C[0],0,0))
        return x,y,int(desc['delta']),plan,y
    assert task in other
    x,y,_,plan=lib.native(task,N,B)
    section=task.replace('_having','_many')
    raw=np.load(catalog/(section+'.npz'))['fault'][:N,:B].astype(int)
    if task.endswith('having'): raw=np.maximum(5,raw)
    return x,y,(1000 if task=='retail_sum' else 1),plan,raw
def model(task,raw,s,k,plan):
    n,b,g=raw.shape
    prior=np.array([comb(k,j)/2**k for j in range(k+1)])
    norm=np.tanh(.5/s)
    if plan:
        unique={}
        ll=np.zeros(n)
        for i,(sizes,states,mult,C,_,_) in enumerate(plan):
            centers=np.asarray(C,dtype=float)
            probs=np.array(mult,dtype=float)/2.**k
            assert abs(probs.sum()-1)<1e-12
            p=np.exp(-np.abs(raw[:,:,i,None]-centers)/s)@probs
            ll+=np.log(p*norm).sum(1)
        return ll,None
    c=np.arange(k+1)[:,None]
    if task=='retail_sum':
        bins=np.arange(48)
        upper=bins*250+125-bins%2
        tab=np.diff(cdf(upper-c*1000,s),axis=1,prepend=0.,append=1.)
        assert np.all(tab>0) and np.allclose(tab.sum(1),1)
        ll=np.log((prior@tab)[raw]).sum((1,2))
    else:
        tab=np.exp(-np.abs(c-np.arange(-1,k+1))/s)*norm
        support=np.exp(-np.abs(raw[...,None]-np.arange(k+1))/s)*norm
        if task.endswith('having'):
            hidden=cdf(5-c[:,0],s)
            support[raw==5]=hidden
            tab=np.pad(tab,((0,0),(0,7)))
            tab[:,k+8]=hidden
        ll=np.log(support@prior).sum((1,2))
    assert np.isfinite(ll).all()
    return ll,np.broadcast_to(tab,(g,*tab.shape))
def score(task,lo,hi):
    now=time.monotonic()
    x,y,d,plan,raw=archive(task)
    assert x.shape[:3]==raw.shape==y.shape and len(x)==N
    models=[model(task,raw,r*d,x.shape[-1],plan) for r in A]
    fit=(models[1][0]>models[0][0]).astype(int)
    assert len(fit)==N
    ss=lib.seed(task+'-shared')
    path=Path('tmp')/f'refit-{task}-{lo}.grid'
    for h in range(lo,hi+1,2):
        dst=Path('outputs')/f'refit-{task}-{h}.npz'
        if dst.exists():continue
        vals=np.zeros((N,2))
        e=h/100
        for i,r in enumerate(A):
            j=np.flatnonzero(fit==i)
            if not len(j):continue
            if plan:
                lp=task.endswith('paired')
                lib.generate(path,plan,r*d,e)
                q=lib.gs.evaluate(path,lp,e,r*d,ss+i*N,y[j],x[j])
            else:
                q=lib.run(models[i][1],x[j],y[j],ss+i*N,e)
            vals[j]=q[:,-1,[0,-1]]
        assert np.isfinite(vals).all() and vals.min()>=0 and vals.max()<=1
        np.savez_compressed(dst.with_suffix('.part.npz'),r=vals,fit=fit,eta=e)
        dst.with_suffix('.part.npz').rename(dst)
        print(task,h,round(time.monotonic()-now,2),np.bincount(fit),flush=True)
def summary():
    for task in other+joins:
        src=[Path('outputs')/f'refit-{task}-{h}.npz' for h in range(2,111,2)]
        have=sum(p.exists() for p in src)
        if have!=55:
            print(task,have,'of',len(src));continue
        z=[np.load(p) for p in src]
        assert all(np.array_equal(v['fit'],z[0]['fit']) for v in z)
        score=np.stack([v['r'] for v in z])
        assert score.shape==(55,N,2)
        tail=np.minimum.accumulate(score,axis=0)
        L=.02*tail.sum(0)
        delta=L[:,0]-L[:,1]
        ci=t.isf(.025/(len(other)+len(joins)),N-1)*delta.std(ddof=1)/np.sqrt(N)
        R=1-.02*tail[:50].sum(0)
        coverage=1-tail[50].mean(0)
        print(task,'PrivGauge Adaptive',L.mean(0),'gain low high',delta.mean(),delta.mean()-ci,delta.mean()+ci,'nominal gap',R.mean(0),'nominal coverage',coverage,'high fit',z[0]['fit'].mean())
if __name__=='__main__':
    if len(sys.argv)==1:summary()
    else:score(sys.argv[1],*map(int,sys.argv[2:]))
