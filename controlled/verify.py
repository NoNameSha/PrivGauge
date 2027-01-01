"""Cross-check survival integration by summing over discrete endpoint masses."""
import hashlib
import pathlib
import numpy as np
from metrics import names, metrics, pair, v

hfiles=pathlib.Path('matrices.sha256')
count=0
with open(hfiles,'w') as out:
    for name in names:
        rr=[]
        for h in range(2,111,2):
            p=pathlib.Path('outputs')/f'{name}-{h}.npz'
            out.write(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n')
            with np.load(p) as z: rr.append(z['r'])
            count+=1
        probs=np.minimum.accumulate(rr,axis=0)
        # Probability of the first missed threshold including endpoints 0 and 1.10.
        masses=-np.diff(probs,axis=0,prepend=1.,append=0.)
        assert np.all(masses>=-1e-9)
        for i,b in enumerate(([2,6,16] if probs.shape[3]==3 else [6])):
            L,R,cv,f=metrics(name,b)
            u=np.arange(56)[:,None,None,None,None]
            theta=np.array([1,.8,2/3])[:,None,None,None]
            m=masses[:,:,:,i,:,:]
            assert np.max(abs((m*u/50).sum(0)-L))<1e-10
            assert np.max(abs((m*np.maximum(theta-u/50,0)).sum(0)-R))<1e-10
            assert np.max(abs((m*(u/50<=theta)).sum(0)-cv))<1e-10
            assert np.min(cv[:,128:].mean(1))>0.8
            if name.startswith('ct') or name=='sm6g8':
                print('rate',name,b,'risk 1/0.8/0.667 WN',v(R[:,128:,2,0].mean(1)))
            if b==6 and name in ['ct6g8','sm6g8','di6g8','hv6g8','new6g8','sq6g8']:
                i=1 if name.startswith('hv') else 0
                D=L[1,128:,1,i]-L[1,128:,1,2]
                print(name,'offgrid shared fitted',v(L[1,128:,1].mean(0)),'contrast',pair(D),'risk',v(R[1,128:,1].mean(0)),'cov',v(cv[1,128:,1].mean(0)))
print('verified files',count)
