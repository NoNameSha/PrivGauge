import numpy as np, opendp.prelude as dp,polars as pl,time,sys,json,os,hashlib
from pathlib import Path
dp.enable_features('contrib')
path=Path('artifacts')
ds,kind=sys.argv[1:3]
rows=json.loads((path/(ds+'_ids.json')).read_text())
g=8;F=10;k=12 if kind=='many' else 6
values=np.asarray([[u[1] for u in row['anchors']+row[kind]] for row in rows],dtype=np.int64)
assert values.shape==(g,k+F)
n,B=(16384,16) if kind=='paired' else (4096,32)
name=ds+'_repeat_'+kind
print(name,n,B,g,k,flush=True)
store={}
def generate(arm,eps):
    rng=np.random.default_rng(int.from_bytes(hashlib.sha256((name+arm).encode()).digest()[:6],'big'))
    masks=rng.integers(0,2,(n,B,g,k),dtype=np.uint8)
    js=masks.sum(axis=-1).astype(np.uint8)
    total=n*B*g;h=65536
    t0=time.monotonic()
    ids=np.repeat(np.arange(h,dtype=np.int64),F+k)
    vals=np.tile(values,(h//g,1)).ravel()
    mask=masks.reshape(-1,k)
    result=np.empty(total,dtype=np.int64)
    agg=dp.len(signed=True) if kind=='many' else pl.col('uid').dp.n_unique(signed=True)
    for start in range(0,total,h):
        pick=np.ones((h,F+k),dtype=bool)
        pick[:,F:]=mask[start:start+h]
        sub=pick.ravel()
        df=pl.DataFrame({'grp':ids[sub],'uid':vals[sub]})
        if start==0:
            ctx=dp.Context.compositor(data=df.lazy(),privacy_unit=dp.unit_of(contributions=1),privacy_loss=dp.loss_of(epsilon=eps),split_evenly_over=1,margins=[dp.polars.Margin(by=['grp'],max_length=F+k,invariant='keys')])
            q=ctx.query().group_by('grp').agg(agg.alias('y'))
            info=q.summarize().to_dicts();print(arm,info,flush=True)
            assert len(info)==1 and abs(info[0]['scale']-1/eps)<1e-5
            measure=q.resolve()
        release=measure(df.lazy()).collect().sort('grp')
        assert np.array_equal(release['grp'].to_numpy(),np.arange(h))
        result[start:start+h]=release['y'].to_numpy()-F
        if start%(h*8)==0:print(arm,start+h,'sec',round(time.monotonic()-t0,2),flush=True)
    y=result.reshape(n,B,g)
    if kind=='paired':
        mu=(masks.reshape(n,B,g,3,2).sum(axis=-1)>0).sum(axis=-1).astype(int)
        store[arm+'_mask']=masks
    else:mu=js.astype(int)
    assert y.min()>-2000 and y.max()<2000
    residual=y-mu
    print(arm,'done',round(time.monotonic()-t0,2),'noise',residual.mean(),residual.std(),flush=True)
    assert abs(residual.mean())<.025
    store[arm]=y.astype(np.int16);store[arm+'_j']=js
for arm,eps in [('fault',1.),('control',.5)]:generate(arm,eps)
out=path/(name+'.npz')
np.savez(path/(name+'.tmp.npz'),**store)
(path/(name+'.tmp.npz')).rename(out)
print('OK',out,flush=True)
