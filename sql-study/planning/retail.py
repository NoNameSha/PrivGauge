"""Freeze the menu choices from simulation and audit public Retail rows."""
from trial import design, menu, lib, G, P
from report import compare, cross
import zipfile, hashlib, io, sys, os, json
from pathlib import Path
from collections import Counter, defaultdict
from time import process_time as cpu
import duckdb
import numpy as np
T=4096
ROOT=Path('retail')
OPS=list(dict.fromkeys(o for o,_,_ in menu()))

def publicdata(path):
    import openpyxl
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='f5385cbb54bbebf7196389109c6b0621faab0c304e3702548165e71c84aede8b'
    with zipfile.ZipFile(path) as z:
        book=openpyxl.load_workbook(io.BytesIO(z.read('Online Retail.xlsx')),read_only=True,data_only=True)
    by=defaultdict(list)
    for idx,r in enumerate(book.active.iter_rows(min_row=2,values_only=True)):
        if r[6] is None or r[3]<=0 or r[5]<=0 or str(r[0]).startswith('C'):continue
        by[r[4].hour].append([idx,int(r[6]),1+int(r[5]>=5)])
    assert idx+1==541909
    groups=[]
    for hour,rows in sorted(by.items(),key=lambda a:(-len(a[1]),a[0])):
        seen=set();fixed=[];rest=[]
        for row in rows:
            if len(fixed)<12 and row[1] not in seen:fixed.append(row);seen.add(row[1])
            else:rest.append(row)
        block=[row for row in rest if row[1] not in seen]
        dup=Counter(r[1] for r in block)
        if len(fixed)<12 or len(block)<16 or sum(c>=2 for c in dup.values())<6:continue
        if min(Counter(r[2] for r in block)[v] for v in [1,2])<6:continue
        groups.append([hour,fixed,block])
        if len(groups)==G:break
    assert len(groups)==G
    trimmed=[]
    for hour,fixed,b in groups:
        freq=Counter(r[1] for r in b);ids=[i for i in freq if freq[i]>=2][:6]
        pairs=[r for i in ids for r in [row for row in b if row[1]==i][:2]]
        low=[r for r in b if r[2]==1][:6]
        high=[r for r in b if r[2]==2][:6]
        trimmed.append([hour,fixed,b[:16],pairs,low,high])
    (ROOT/'pools.json').write_text(json.dumps(trimmed))
    print('eligible hours',[a[0] for a in trimmed])

def rows(pool,k):
    dbrows=[]
    for g,(_,fixed,b,pairs,low,high) in enumerate(json.loads((ROOT/'pools.json').read_text())):
        if OP=='bonus':
            anchors=b[:16-k];picks=b[16-k:]
        else:
            anchors=fixed[:12 if pool=='n' else 10]
            picks=dict(a=b,p=pairs,u=pairs[::2],l=low,h=high,n=b,t=b)[pool][:k]
        assert len(picks)==k and len(set(q[0] for q in picks+anchors))==k+len(anchors)
        dbrows.extend([(g,-1,*q) for q in anchors]+[(g,j,*q) for j,q in enumerate(picks)])
    return dbrows

def sql(db,masks):
    # DuckDB evaluates grouped SQL on each masked table. Release noise
    # and thresholding are downstream, outside DuckDB.
    g=np.arange(len(masks))%G
    db.register('masks',{'id':np.arange(len(masks)),'g':g,'mask':masks})
    view='(select * from x union all select * from x where w=2)' if OP=='union' else 'x'
    expr=dict(count='count(*)',sum='sum(w)',distinct='count(distinct buyer)',having='count(*)',
              case='sum(case when w=2 then 3 else 1 end)',union='count(*)',
              bonus='count(*) + cast(count(*)=16 as int)')[OP]
    ans=db.execute(f'''with x as (select id,rid,buyer,w from masks join rows using(g)
        where bitno=-1 or ((mask >> greatest(bitno,0)) & 1)=1)
        select m.id,coalesce(a.y,0) as y from masks m left join
        (select id,{expr} as y from {view} group by id) a on a.id=m.id order by m.id''').fetchnumpy()['y']
    db.unregister('masks')
    return np.asarray(ans,dtype=np.int64)

def freeze(op):
    folder=Path(os.environ.get('PILOT','outputs'))
    d={};e={};e16={}
    for o,p,k in menu():
        if o!=op:continue
        pilots=[]
        for h in range(5,111,5):
            with np.load(folder/f'{o}-{p}{k}-{h}.npz') as f:
                pilots.append(f['pilot'])
                if h==(10 if op=='bonus' else 50):d[k,p]=f['pilotpower'].mean(0)
        mu=np.minimum.accumulate(np.stack(pilots),axis=0).sum(0).mean(0)/20
        e[k,p]=mu[0];e16[k,p]=mu[-1]
    out=[]
    for i in (0,1):
        b,k,p=min((cross(compare(v[:,i],.8,P,2*16*len(d))),k,p) for (k,p),v in d.items())
        assert b<=16
        out.append(dict(reserve=b,D=(k,p),E=min(e,key=lambda a:(-e[a][i],a)),E16=min(e16,key=lambda a:(-e16[a][i],a))))
    # The same design for each method is a result of the pilots. Only
    # distinct winning inputs need new releases. Guard against silent changes.
    assert all(out[0][goal]==out[1][goal] for goal in ['D','E','E16'])
    return out

def execute(op,choice):
    import opendp.prelude as dp
    dp.enable_features('contrib')
    db=duckdb.connect(config={'threads':1})
    timings={}
    tm=cpu()
    for o,p,k in menu():
        if o!=op:continue
        db.execute('create or replace table rows(g int,bitno int,rid int,buyer int,w int)')
        db.executemany('insert into rows values(?,?,?,?,?)',rows(p,k))
        tab,*_=design(o,p,k)
        ans=sql(db,np.repeat(np.arange(2**k),G)).reshape(-1,G)
        assert np.all(ans-ans[0]==tab[:,None])
    timings['verify_menu']=cpu()-tm
    for k,p in sorted(set(tuple(choice[0][goal]) for goal in ('D','E','E16'))):
        tag=f'{op}-{p}{k}'
        db.execute('create or replace table rows(g int,bitno int,rid int,buyer int,w int)')
        db.executemany('insert into rows values(?,?,?,?,?)',rows(p,k))
        tab,sz,_,mult,C,s,t,d=design(op,p,k)
        assert d==s and sz==[k]
        base=sql(db,np.zeros(G,dtype='int64'))
        path=Path('tmp')/tag
        path.write_text(('1 '+str(k)+'\n'+''.join(f'{u} {j} {m}\n' for j,(u,m) in enumerate(zip(C,mult))))*G)
        eta=.1 if op=='bonus' else .5
        times=[];result={}
        for arm,b in [('alt',16),('null',6)]:
            st=cpu()
            rng=np.random.default_rng(lib.seed('retail-'+arm+tag))
            x=rng.integers(0,2,(T,b,G,k),dtype='uint8')
            mask=x@(1<<np.arange(k))
            ts=cpu()
            centers=sql(db,mask.ravel()).reshape(mask.shape)
            tq=cpu()
            assert np.all(centers-base==tab[mask])
            scale=float(s if arm=='alt' else s/eta)
            m=dp.m.make_laplace(dp.vector_domain(dp.atom_domain(T=int)),dp.l1_distance(T=int),scale=scale)
            assert abs(m.map(s)-s/scale)<1.e-10
            # Each logical call is a vector over eight public groups. Batch
            # only for FFI throughput; the samples are independent.
            tn=cpu()
            y=np.asarray(m(centers.ravel().tolist()),dtype='int64').reshape(mask.shape)
            if op=='having':y=np.where(y>=13,y,12)
            y=y-base
            td=cpu()
            seed=lib.seed('retail-forecasts-'+arm+tag)
            def score(x,y,e):
                if op!='having':return lib.evaluate(path,False,e,s,seed,y,x)[:,:,[0,2]]
                assert t==1
                u=np.exp(-abs(np.arange(k+1)[None,:]-C[:,None])/s)
                r=np.exp(-1/s)
                u[:,0]=r**C/(1+r)
                u[:,1:]*=np.tanh(.5/s)
                return lib.run(np.tile(u[None],(G,1,1)),x,np.clip(y,0,k),seed,e)[:,:,[0,2]]
            z=score(x,y,eta);te=cpu()
            result[arm]=z
            if arm=='alt':
                width=16 if op=='bonus' else 6
                result['grid']=np.stack([score(x[:,:width],y[:,:width],h/100)[:,[5,15] if width==16 else [5]] for h in range(5,111,5)])
            times.append([ts-st,tq-ts,td-tn,te-td,cpu()-te])
        path.unlink()
        np.savez_compressed(ROOT/(tag+'.npz'),**result,times=times)
        timings[tag]=times
    print('done',op,choice,timings)

if __name__=='__main__':
    ROOT.mkdir(exist_ok=True)
    if sys.argv[1]=='freeze':
        choices={op:freeze(op) for op in OPS}
        (ROOT/'frozen.json').write_text(json.dumps(choices))
        publicdata(Path(sys.argv[2]))
    else:
        OP=sys.argv[1]
        execute(OP,json.loads((ROOT/'frozen.json').read_text())[OP])
