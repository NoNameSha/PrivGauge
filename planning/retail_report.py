"""Check inversion against direct probability summation and print fresh outcomes."""
from retail import ROOT,OPS,T
from report import cross,KL
import numpy as np, json,hashlib
from scipy.stats import t
def band(y):
    v=y.mean(0)
    tol=T*KL(v,.8)<=np.log(2*8*2*16/.05)
    return f'{cross(v>=.8)}[{cross((v>=.8)|tol)},{cross((v>=.8)&~tol)}]'
def ci(v):
    m=v.mean()
    r=t.isf(.05/(2*32),T-1)*v.std(ddof=1)/np.sqrt(T)
    return f'{m:.4f}[{m-r:.4f},{m+r:.4f}]'
def row(a):return ' '.join('%.5f'%x for x in a)
choices=json.loads((ROOT/'frozen.json').read_text())
for op in OPS:
    results={}
    print(op,'locked pilot choices (PrivGauge / Adaptive)',choices[op])
    for k,p in sorted({tuple(row[g]) for row in choices[op] for g in ('D','E','E16') if row[g] is not None}):
        tag=f'{op}-{p}{k}'
        with np.load(ROOT/(tag+'.npz')) as z:
            surv=np.minimum.accumulate(z['grid'],0)
            mass=-np.diff(surv,axis=0,prepend=1.,append=0.)
            alt=z['alt'];control=z['null'][:,-1];times=z['times'][0]
            assert alt.shape==(T,16,2) and control.shape==(T,2)
            assert np.allclose(z['grid'][1 if op=='bonus' else 9,:,0],alt[:,5])
            assert mass.min()>=-1.e-10
            L=surv.sum(0)/20
            R=1-surv[:20].sum(0)/20
            C=1-surv[20]
            v=np.arange(23)/20
            for a,b in [(L,v),(R,np.maximum(0,1-v)),(C,v<=1)]:
                assert np.allclose(a,np.tensordot(b,mass,axes=1))
            results[k]=[L,alt]
            print(tag,'P6',row(alt[:,5].mean(0)),'control',row(control.mean(0)),
                  'B80',*(band(alt[:,:,i]) for i in (0,1)),
                  'reserve',*((str(d['reserve'])+'@%.5f'%alt[:,d['reserve']-1,i].mean() if d['D']==[k,p] and d['reserve'] is not None and 1<=d['reserve']<=alt.shape[1] else 'NA') for i,d in enumerate(choices[op])))
            print('risk',tag,'L6',row(L[:,0].mean(0)),'risk',row(R[:,0].mean(0)),'coverage',row(C[:,0].mean(0)),
                  'P6diff',ci(alt[:,5,0]-alt[:,5,1]),'Ldiff',ci(L[:,0,0]-L[:,0,1]),'Rgain',ci(R[:,0,1]-R[:,0,0]))
            print('per-audit CPU ms',tag,row(times*1000/T))
            if op=='bonus':print('mode',tag,'P3',row(alt[:,2].mean(0)),'L16',row(L[:,1].mean(0)))
    if op=='bonus' and all(row['D'] and row['D'][0]==16 and row['E'][0]==1 and row['E16'][0]==1 for row in choices[op]):
        for i in [0,1]:
            print('D-E power3',ci(results[16][1][:,2,i]-results[1][1][:,2,i]),
                  'E-D L6,16',*[ci(results[1][0][:,j,i]-results[16][0][:,j,i]) for j in [0,1]])
with (ROOT/'sha256.txt').open('w') as out:
    for path in sorted([*ROOT.glob('*.npz'),*ROOT.glob('*.json')]):
        out.write(hashlib.sha256(path.read_bytes()).hexdigest()+'  '+str(path)+'\n')
print('complete')
