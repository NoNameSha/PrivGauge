"""Select from simulation alone and tabulate paired fresh-audit results."""
from trial import menu, N, P
from scipy.stats import t
from scipy.special import rel_entr
import numpy as np
from pathlib import Path
import hashlib
def KL(v,w):
    return rel_entr(v,w)+rel_entr(1-v,1-w)
def cross(a):
    wins=np.flatnonzero(a)
    return 1+int(wins[0]) if wins.size else 17
def paired(d):
    m=d.mean()
    radius=d.std(ddof=1)*t.isf(.05/(2*100),N-1)/np.sqrt(N)
    return f'{m:+.4f}[{m-radius:+.4f},{m+radius:+.4f}]'
def compare(z,goal,trials,n):
    return (z>=goal)&(trials*KL(z,goal)>=np.log(n/.05))
def band(y):
    v=y.mean(0)
    tol=N*KL(v,.8)<=np.log(2*len(list(menu()))*2*16/.05)
    return f'{cross(v>=.8)}[{cross((v>=.8)|tol)},{cross((v>=.8)&~tol)}]'
def load(op,pool,k):
    inputs=[]
    for h in range(5,111,5):
        f=Path('outputs')/f'{op}-{pool}{k}-{h}.npz'
        with np.load(f) as z:
            inputs.append(dict(z))
            for a in ('pilot','test'):
                assert (z[a]>=0).all() and (z[a]<=1).all()
    q=inputs[1 if op=='bonus' else 9]
    info=dict(power=q['testpower'],plan=q['pilotpower'],control=q['null'],effect=q['effect'])
    for name in ['test','pilot']:
        surv=np.minimum.accumulate(np.stack([z[name] for z in inputs]),axis=0)
        mass=-np.diff(surv,axis=0,prepend=1.,append=0.)
        assert mass.min()>=-1e-10
        v=np.arange(23)/20
        mu=surv.sum(0)/20
        assert np.allclose(mu,np.tensordot(v,mass,axes=1))
        info[name]=mu
        if name=='test':
            info['risk']=1-surv[:20].sum(0)/20
            info['coverage']=1-surv[20]
            assert np.allclose(info['risk'],np.tensordot(np.maximum(0,1-v),mass,axes=1))
    info['cost']=np.array([q['times'][0],q['times'][1:3].sum(),q['times'][3:5].sum()/N*1000,
        sum(z['times'][0] for z in inputs),sum(z['times'][1:3].sum() for z in inputs),
        sum(z['times'][3:5].sum() for z in inputs)/N*1000])
    return info
def result(op):
    M={(k,pool):load(op,pool,k) for o,pool,k in menu() if o==op}
    for key,z in M.items():
        print(op,key, 'B80',*(band(z['power'][:,:,i]) for i in [0,1]),'P6',z['power'][:,5].mean(0),'L',z['test'].mean(0).ravel(),'CTRL',z['control'].mean(0))
    def detect(key,i):
        p=M[key]['plan'][:,:,i].mean(0)
        b=cross(compare(p,.8,P,2*16*len(M)))
        return (b,key[0],key[1])
    def estim(key,i,j):
        return -M[key]['pilot'][:,j,i].mean(),key[0],key[1]
    D=[min(M,key=lambda key:detect(key,i)) for i in (0,1)]
    E=[min(M,key=lambda key:estim(key,i,0)) for i in (0,1)]
    if any(detect(key,i)[0]>16 for i,key in enumerate(D)):
        for i,key in enumerate(D):
            b=detect(key,i)[0]
            print(op,i,"reservation",b if b<=16 else "unavailable","D",key if b<=16 else None,"E",E[i])
        print(op,"No matched reservation contrast through 16 calls.")
        return
    print('COST',op,np.sum([z['cost'] for z in M.values()],0))
    for i,(d,e) in enumerate(zip(D,E)):
        w,u=M[d],M[e]
        b=detect(d,i)[0]; v=w['power'][:,:,i]
        print(op,i,'D',d,'res',b,'at',round(v[:,b-1].mean(),5),'B80',band(v),
              'oracle',min((cross(z['power'][:,:,i].mean(0)>=.8),key) for key,z in M.items()),
              'P6',round(v[:,5].mean(),5),'FP',round(w['control'][:,i].mean(),5),'E',e,
              'LRC',*(round(u[h][:,0,i].mean(),5) for h in ('test','risk','coverage')),
              'bestL',max((round(z['test'][:,0,i].mean(),5),key) for key,z in M.items()),
              'costDE',round(w['cost'][2],3),round(u['cost'][5],3))
        for j in range(u['test'].shape[1]):
            ej=min(M,key=lambda key:estim(key,i,j)); uj=M[ej]
            print('MODE',op,i,[6,16][j],d,ej,'L(D,E)',round(w['test'][:,j,i].mean(),4),round(uj['test'][:,j,i].mean(),4),
                  'E-D',paired(uj['test'][:,j,i]-w['test'][:,j,i]),'E B80',band(uj['power'][:,:,i]),
                  'power at D',round(uj['power'][:,b-1,i].mean(),4),
                  'gainD',paired(v[:,b-1]-uj['power'][:,b-1,i]))
    print('free',op,'power',paired(M[D[0]]['power'][:,5,0]-M[D[1]]['power'][:,5,1]),
          'L',paired(M[E[0]]['test'][:,0,0]-M[E[1]]['test'][:,0,1]))
if __name__=='__main__':
    np.set_printoptions(precision=4)
    for op in dict.fromkeys(o for o,_,_ in menu()):result(op)
    with open('checksums.sha256','w') as out:
        for path in sorted(Path('outputs').glob('*.npz')):
            out.write(hashlib.sha256(path.read_bytes()).hexdigest()+'  '+str(path)+'\n')
    print('complete')
