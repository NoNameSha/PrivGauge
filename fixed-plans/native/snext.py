import os,sqlite3,sys,time,json
from pathlib import Path
import snsql
import numpy as np
root=Path('artifacts')
groups=json.loads((root/'retail_ids.json').read_text())
queries={
    'count':'SELECT gid, COUNT(*) AS n FROM main.counts GROUP BY gid',
    'having':'SELECT gid, COUNT(*) AS n FROM main.counts GROUP BY gid HAVING COUNT(*) >= 16',
    'having_alias':'SELECT gid, COUNT(*) AS n FROM main.counts GROUP BY gid HAVING n >= 16',
    'limit':'SELECT gid, COUNT(*) AS n FROM main.counts GROUP BY gid ORDER BY n DESC, gid LIMIT 3',
    'top':'SELECT TOP 3 gid, COUNT(*) AS n FROM main.counts GROUP BY gid ORDER BY n DESC, gid',
    'distinct':'SELECT gid, COUNT(DISTINCT uid) AS n FROM main.counts GROUP BY gid',
}
md={'db':{'main':{'counts':{'row_privacy':True,'censor_dims':False,'clamp_counts':False,'gid':{'type':'int'},'uid':{'type':'int','nullable':False}}}}}
ds=sys.argv[1];task='distinct';shard=int(sys.argv[2]);which=sys.argv[3]
assert task in ('having','distinct')
groups=json.loads((root/(ds+'_ids.json')).read_text())
name='more/'+ds+'_'+str(shard)+'_'+which+'_sql_'+('paired' if task=='distinct' else 'having')
K=6 if task=='distinct' else 12
N,B,G=256,32,8
q=queries[task]
out={};t0=time.monotonic()
real=[[int(x[1]) for x in r['anchors']+r['paired' if task=='distinct' else 'many']] for r in groups]
for arm,eps in [('fault',1.),('control',.5)]:
    if which!=arm:continue
    rng=np.random.default_rng(970178+shard*1000+(10 if ds=='click' else 0)+(1 if arm=='fault' else 2)+100*K)
    db=sqlite3.connect(':memory:')
    db.execute('CREATE TABLE counts(gid INTEGER, uid INTEGER)')
    reader=snsql.from_connection(db,privacy=snsql.Privacy(epsilon=eps,delta=0.),metadata=md)
    sub,rew=reader._rewrite(q)
    ms=reader._get_mechanisms(sub)
    print(name,arm,reader.get_privacy_cost(q),str(sub),str(rew),[(str(m),m.scale,m.epsilon) for m in ms if m],flush=True)
    mask=rng.integers(0,2,size=(N,B,G,K),dtype=np.uint8)
    arr=np.full((N,B,G),-999,np.int32);counts=mask.sum(-1).astype(np.int16)
    def feed(mm):
        for j,x in enumerate(mm):
            row=real[j%G]
            for p in row[:10]:yield j,p
            for i,v in enumerate(x):
                if v:yield j,row[i+10]
    for i in range(0,N,16):
        m=mask[i:i+16].reshape(-1,K)
        db.execute('DELETE FROM counts');db.executemany('INSERT INTO counts VALUES (?,?)',feed(m))
        res=reader.execute(q)
        vals=arr[i:i+16].reshape(-1)
        for j,z in res[1:]:
            assert float(z).is_integer() and vals[int(j)]==-999
            vals[int(j)]=int(z)-10
        if task=='having':assert np.all((vals==-999)|(vals>=6))
        else:assert np.all(vals!=-999)
        if i in (0,256,1024):print('progress',i,len(res),time.monotonic()-t0,flush=True)
    if task=='distinct':
        out[arm+'_mask']=mask
        offset=(mask.reshape(N,B,G,3,2).sum(-1)>0).sum(-1).astype(int)
        print('residual',np.mean(arr-offset),np.std(arr-offset),flush=True)
    else:
        print('observed',np.mean(arr>=6),flush=True)
    out[arm]=arr
    out[arm+'_j']=counts
    db.close()
np.savez(root/(name+'.npz'),**out)
print('OK',time.monotonic()-t0,flush=True)

