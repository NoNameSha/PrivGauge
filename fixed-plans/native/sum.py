import os,sys,time,json,hashlib,importlib.metadata as md
from pathlib import Path
import opendp.prelude as dp,polars as pl,numpy as np
dp.enable_features("contrib")
start=time.monotonic()
N,G,K,B,F,R=2048,8,12,64,20,16384
task='retail_sum'
C=1000
groups=json.loads(Path('retail_sum.json').read_text())['groups']
anchors=[[item[1] for item in group["anchors"]] for group in groups]
assert len(groups)==G
for group in groups:
    assert len(group["candidates"])==K and all(item[1]==C for item in group["candidates"])
assert len({i for g in groups for i,v in g["anchors"]+g["candidates"]})==G*(K+F)
anchors=np.array(anchors,dtype='int64')
assert anchors.shape==(G,F)
def getframe(J):
    n=J.size
    V=np.full((n,F+K),C,dtype='int64')
    V[:,:F].reshape(-1,G,F)[:]=anchors
    lengths=F+J.ravel()
    y=V[np.arange(F+K)<lengths[:,None]]
    grp=np.repeat(np.arange(n),lengths)
    assert len(y)==len(grp)
    return pl.DataFrame({'g':grp,'a':y}).lazy()
def measurement(eps):
    data=getframe(np.zeros((1,G),dtype=int))
    ctx=dp.Context.compositor(data=data,privacy_unit=dp.unit_of(contributions=1),privacy_loss=dp.loss_of(epsilon=eps),split_evenly_over=1,margins=[dp.polars.Margin(by=['g'],max_length=F+K,invariant='keys')])
    expr=pl.col('a').dp.sum((0,C))
    q=ctx.query().group_by('g').agg(expr)
    print('native_summary',eps,q.summarize().to_dicts(),flush=True)
    return q.resolve()
def collect(m,J,tag):
    js=J.reshape(-1,G)
    blocks=[]
    for i in range(0,len(js),8192):
        sub=js[i:i+8192]; lf=getframe(sub)
        res=m(lf).collect().sort('g')
        assert np.array_equal(res['g'].to_numpy(),np.arange(sub.size))
        yy=res['a'].to_numpy()
        codes=np.clip(np.rint((yy-anchors.sum(1)[np.arange(len(yy))%G])/(C/4)),0,K*4)
        blocks.append(codes.astype('uint8').reshape(sub.shape))
        if i==0 or (i//8192)%4==3:print(task,tag,len(blocks),round(time.monotonic()-start,1),flush=True)
    return np.concatenate(blocks).reshape(J.shape)
results={}
fault=measurement(1.)
grid=list(range(49))
T=np.repeat(np.arange(K+1,dtype=np.uint8),R)[:,None].repeat(G,1)
train_out=collect(fault,T,'train').reshape(K+1,R,G).transpose(2,0,1)
counts=np.stack([np.count_nonzero(train_out==x,axis=2) for x in range(len(grid))],axis=2)
assert np.all(counts.sum(2)==R)
results['train']=(counts+.5)/(R+.5*len(grid));results['train_raw']=train_out
print('Training example G0 J0,J6,J12',results['train'][0,[0,6,12]],flush=True)
for a,meas in [('fault',fault),('control',measurement(.5))]:
    seed=int.from_bytes(hashlib.sha256((task+'_'+a).encode()).digest()[:6],'big')
    J=np.random.default_rng(seed).binomial(K,.5,size=(N,B,G)).astype('uint8')
    y=collect(meas,J,a)
    results[a]=y;results[a+'_j']=J
    print('outcomes',a,np.bincount(y.ravel()),flush=True)
results['candidates']=np.array(grid)
tmp=Path(task+'.out.npz')
np.savez(tmp,**results)
tmp.rename(task+'.npz')
print('complete',task,round(time.monotonic()-start,1),flush=True)

