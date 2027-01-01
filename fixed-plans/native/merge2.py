import numpy as np
from pathlib import Path
p=Path('artifacts')
for ds in ('retail','click'):
    records={}
    for arm in ('fault','control'):
        files=[]
        for i in range(8):
            files.append(np.load(p/f'more/{ds}_{i}_{arm}_sql_paired.npz'))
        for k in ['', '_j','_mask']:
            records[arm+k]=np.concatenate([d[arm+k] for d in files])
        m=records[arm+'_mask'];y=records[arm]
        assert m.shape==(2048,32,8,6) and np.array_equal(m.sum(-1),records[arm+'_j'])
        assert np.unique(m[:,0].reshape(2048,-1),axis=0).shape[0]==2048
        true=(m.reshape(2048,32,8,3,2).sum(-1)>0).sum(-1).astype(int)
        print(ds,arm,(y-true).mean(),(y-true).std())
    np.savez(p/f'{ds}_long_sql_paired.npz',**records)
print('OK')
