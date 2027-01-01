"""Two-price Retail sums. Run in an empty directory on the compute server.

Use the bundled study root (controlled subdirectory) and public row pools produced
by planning/retail.py. Set PRIVGAUGE_SRC and RETAIL_POOLS to override the defaults.
Run python mixed.py run, then python mixed.py report. Set JOBS as appropriate.
Use BASE_WEIGHT=1, 2 or 3 consistently in each fresh experiment directory.
"""
from pathlib import Path
import sys, os, json, math, itertools, multiprocessing as mp
from time import process_time, monotonic
D=Path('../../sql-choice')
src=Path(os.getenv('PRIVGAUGE_SRC',D/'round-3/src'))
pools=Path(os.getenv('RETAIL_POOLS',D/'round-2/planning/retail/pools.json'))
sys.path.insert(0,str(src/'controlled'))
import scores as lib
from study import grid
import numpy as np
from scipy.stats import t
import duckdb
B,G,P,N=6,8,512,4096
names=['WN','PooledLP','Nested','Adaptive']
plans=[(a,b) for a in range(5) for b in range(3) if a+b]
base=int(os.getenv('BASE_WEIGHT','1'))
assert base in (1,2,3)
delta=base+1
scales=[float(delta),1.5*delta]
h=range(5,111,5)
tmp=Path('tmp')
out=Path('out')
def data(l,r,stage):
    k=l+r
    tag=f'{l}L{r}H'
    a=np.array([base]*l+[delta]*r)
    rng=np.random.default_rng(lib.seed(f'mixed-fresh-{stage}-{tag}'))
    x=rng.integers(0,2,(P*2 if stage=='pilot' else N,B,G,k),dtype=np.uint8)
    mu=x@a
    if stage=='pilot':
        prob=-np.expm1(-1/np.repeat(scales,P)[:,None,None])
        y=mu+rng.geometric(prob,size=mu.shape)-rng.geometric(prob,size=mu.shape)
    else:
        import opendp.prelude as dp
        dp.enable_features('contrib')
        db=duckdb.connect(config={'threads':1})
        db.execute('create table lines(g int,rid bigint, w int,bitno int)')
        rows=[];fixed=[]
        for g,(_,anchors,_,_,lo,hi) in enumerate(json.loads(pools.read_text())):
            choices=lo[:l]+hi[:r];anchor=anchors[:10]
            assert len(set(m[0] for m in choices+anchor))==k+10
            assert [z[2]+base-1 for z in choices]==list(a)
            fixed.append(sum(z[2]+base-1 for z in anchor))
            rows.extend((g,rid,w,-1) for rid,uid,w in anchor)
            rows.extend((g,rid,w,i) for i,(rid,uid,w) in enumerate(choices))
        assert len(fixed)==G
        db.executemany('insert into lines values (?,?,?,?)',rows)
        masks=(x@(1<<np.arange(k))).reshape(-1)
        db.register('masks',dict(i=np.arange(masks.size),g=np.arange(masks.size)%G,mask=masks))
        released=db.execute(f'''select i, sum(w+{base-1})::bigint as y from masks join lines using(g)
           where bitno=-1 or ((mask >> greatest(bitno,0)) & 1)=1 group by i order by i''').fetchnumpy()['y'].reshape(mu.shape)
        assert np.all(mu==released-fixed)
        db.close()
        s=1.25*delta
        m=dp.m.make_laplace(dp.vector_domain(dp.atom_domain(T=int)),dp.l1_distance(T=int),scale=s)
        assert abs(m.map(delta)-.8)<1.e-10
        y=np.asarray(m(released.ravel().tolist()),dtype=np.int64).reshape(mu.shape)-fixed
    # Fit from the reports only, integrating over all masks. The same
    # likelihood is used by all methods and all thresholds for this plan.
    prior=np.bincount(((np.arange(1<<k)[:,None]>>np.arange(k))&1)@a)/2**k
    ll=np.array([np.log((np.exp(-abs(y[...,None]-np.arange(len(prior)))/s)@prior)*np.tanh(.5/s)).sum((1,2)) for s in scales])
    fit=ll.argmax(axis=0)
    np.savez(out/f'{stage}-{tag}.npz',x=x,y=y,fit=fit)
    return tag

def score(task):
    l,r,level,stage=task
    tag=f'{l}L{r}H'
    a=[(w,t) for w,t in ((base,l),(delta,r)) if t>0]
    sizes=[t for w,t in a]
    states=list(itertools.product(*(range(z+1) for z in sizes)))
    C=np.array(states)@np.array([w for w,t in a])
    mult=[math.prod(math.comb(z,j) for z,j in zip(sizes,v)) for v in states]
    with np.load(out/f'{stage}-{tag}.npz') as z:
        x,y,fit=z['x'],z['y'],z['fit']
    v=np.zeros((len(x),4))
    for j,s in enumerate(scales):
        path=tmp/f'{tag}-{level}-{j}.grid'
        if not path.is_file():grid(path,sizes,states,mult,C,s,level/100,G)
        idx=fit==j
        if idx.any():v[idx]=lib.evaluate(path,True,level/100,s,lib.seed(f'{stage}-{j}-{tag}-pred'),y[idx],x[idx])[:,-1]
    assert np.isfinite(v).all() and v.min()>=0 and v.max()<=1
    np.save(out/f'{stage}-{tag}-{level}.npy',v)
    return tag
def integrate(l,r,stage):
    tag=f'{l}L{r}H'
    surv=np.minimum.accumulate(np.array([np.load(out/f'{stage}-{tag}-{e}.npy') for e in h]),axis=0)
    L=surv.sum(0)/20
    C=1-surv[16]
    R=.8-surv[:16].sum(0)/20
    masses=-np.diff(surv,axis=0,prepend=1.,append=0.)
    u=np.arange(23)/20
    for v,a in [(L,u),(C,u<=.8),(R,np.maximum(0,.8-u))]:
        assert np.allclose(np.tensordot(a,masses,axes=1),v)
    return L,R,C
def freeze():
    pilots={p:integrate(*p,'pilot')[0].mean(0) for p in plans}
    for p,v in pilots.items():print('pilot',p,*['%.5f'%m for m in v],flush=True)
    return [min(plans,key=lambda p:(-pilots[p][i],sum(p),p)) for i in range(4)]
def run():
    tmp.mkdir(exist_ok=True);out.mkdir(exist_ok=True)
    for stage in ['pilot','test']:
        start=monotonic()
        with mp.get_context('fork').Pool(int(os.getenv('JOBS','8'))) as pool:
            pool.starmap(data,[(l,r,stage) for l,r in plans],chunksize=1)
            print('prepared',stage,monotonic()-start,flush=True)
            for i,_ in enumerate(pool.imap_unordered(score,[(l,r,j,stage) for l,r in reversed(plans) for j in h],chunksize=1)):
                if i%50==0:print(stage,i,monotonic()-start,flush=True)
        if stage=='pilot':
            winners=freeze()
            print('locked',winners,flush=True)
            (out/'frozen.json').write_text(json.dumps(winners))
        print('done',stage,monotonic()-start, flush=True)
if __name__=='__main__' and sys.argv[1]=='run':run()
def ci(d):
    # Bonferroni across all score and selected-plan contrasts for all settings.
    m=d.mean()
    half=t.isf(.05/(2*600),N-1)*d.std(ddof=1)/np.sqrt(N)
    return '%.5f[%.5f,%.5f]'%(m,m-half,m+half)

def report():
    from scipy.special import rel_entr
    winner=freeze()
    assert [tuple(s) for s in json.loads((out/'frozen.json').read_text())]==winner
    show=lambda a:','.join('%.5f'%m for m in a)
    print('weights',base,delta,'order',names,'chosen',winner)
    vals={p:integrate(*p,'test') for p in plans}
    for p,(l,r,c) in vals.items():
        with np.load(out/f'test-{p[0]}L{p[1]}H.npz') as z:fh=z['fit'].mean()
        print('test',p,'L',show(l.mean(0)),'risk',show(r.mean(0)),'coverage',show(c.mean(0)),'fit_hi',round(fh,4))
        for i,j in itertools.combinations(range(4),2):
            print('cross',p,names[i],names[j],ci(l[:,i]-l[:,j]),'risk saving',ci(r[:,j]-r[:,i]))
    def lb(v):
        lo,hi=0.,v
        for _ in range(60):
            mid=(lo+hi)/2
            if N*(rel_entr(v,mid)+rel_entr(1.-v,1.-mid))>math.log(168/.05):lo=mid
            else:hi=mid
        return lo
    print('joint coverage lower limit',lb(min(q[2].mean(0).min() for q in vals.values())))
    L,R,C=[np.column_stack([vals[p][z][:,i] for i,p in enumerate(winner)]) for z in range(3)]
    print('selected',winner,'L',show(L.mean(0)),'risk',show(R.mean(0)),'coverage',show(C.mean(0)))
    for i,j in itertools.combinations(range(4),2):
        print('free',names[i],names[j],ci(L[:,i]-L[:,j]),'risk saving',ci(R[:,j]-R[:,i]))
    for p in [(0,2),(4,2)]:
        for i,name in enumerate(names):
            print('selection-vs',p,name,ci(L[:,i]-vals[p][0][:,i]),'risk saving',ci(vals[p][1][:,i]-R[:,i]))
    print('complete')
if __name__=='__main__' and sys.argv[1]=='report':report()
