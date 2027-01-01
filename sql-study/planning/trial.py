"""Generate the public menu and replay the release channel on independent masks."""
import sys, os, itertools
from pathlib import Path
from math import comb, prod
from time import process_time as cpu
import numpy as np
import duckdb
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'controlled'))
import scores as lib
from study import grid, mass
P,N,G=1024,2048,8
SIX=6
def menu():
    for op,pools in dict(count='a',sum='lh',distinct='pu',having='nt',case='lh',union='lh',bonus='a').items():
        for pool in pools:
            for k in ([2,4,6] if pool=='p' else [1,2,4,8,16] if op=='bonus' else [1,2,4,6]):
                yield op,pool,k

def design(op,pool,k):
    # Equally accessible rows, ordered within a cohort by public row number.
    # The last column is the source row's candidate bit, or -1 for an anchor.
    candidates=16 if op=='bonus' else 6
    catalog=[(i,50+i//2,1+i%2) for i in range(2*candidates)]
    if op=='distinct' and pool=='p': picks=catalog[:k]
    elif op=='distinct':picks=catalog[::2][:k]
    elif pool in ('l','h'):picks=[r for r in catalog if r[2]==(2 if pool=='h' else 1)][:k]
    else:picks=catalog[:k]
    a=16-k if op=='bonus' else 12 if pool=='n' else 10
    anchors=[(-i-1,i,1) for i in range(a)]
    f=dict(count='count(*)',sum='sum(w)',distinct='count(distinct buyer)',having='count(*)',
           case='sum(case when w=2 then 3 else 1 end)',union='count(*)',
           bonus='count(*) + cast(count(*)=16 as int)')[op]
    view='(select * from x union all select * from x where w=2)' if op=='union' else 'x'
    db=duckdb.connect(config={'threads':1})
    db.execute('create table t(rid int, buyer int, w int, bitno int)')
    db.executemany('insert into t values (?,?,?,?)', [(*r,-1) for r in anchors]+[(*r,j) for j,r in enumerate(picks)])
    sql=f'''with x as (select m,rid,buyer,w from range({2**k}) q(m) cross join t
       where bitno=-1 or ((m >> greatest(bitno,0)) & 1)=1)
       select masks.i,coalesce(v.y,0) from range({2**k}) masks(i)
       left join (select m,{f} as y from {view} group by m) v on i=m order by i'''
    truth=db.execute(sql).fetchnumpy()
    tab=np.array(list(truth.values())[-1],dtype='int64')
    db.close()
    tab-=int(tab[0])
    sizes=[2]*(k//2) if pool=='p' else [k]
    states=list(itertools.product(*(range(t+1) for t in sizes)))
    mult=[prod(comb(c,j) for c,j in zip(sizes,z)) for z in states]
    idx={z:i for i,z in enumerate(states)}
    C=np.full(len(states),-1)
    for mask,answer in enumerate(tab):
        off=0; z=[]
        for c in sizes:
            z.append(bin((mask>>off)&((1<<c)-1)).count('1'));off+=c
        j=idx[tuple(z)]
        assert C[j] in (-1,answer)
        C[j]=answer
    assert sum(mult)==len(tab) and (C>=0).all()
    delta=dict(count=1,sum=2,distinct=1,having=1,case=3,union=2,bonus=2)[op]
    diff=max(abs(tab[i]-tab[i^(1<<j)]) for i in range(len(tab)) for j in range(k))
    assert diff<=delta
    return tab,sizes,states,mult,C,delta,13-a,diff

def simulate(op,pool,k,h):
    start=cpu()
    name=f'{op}-{pool}{k}'; out=Path('outputs')/f'{name}-{h}.npz'
    tab,sizes,states,mult,C,s,t,d=design(op,pool,k)
    eta=(.1 if op=='bonus' else .5)
    claim=round(eta*100)==h
    e=h/100
    g=G; b=16 if op=='bonus' or claim else SIX
    # Common random numbers across the grid and the cohort choices. Trials are
    # independent across splits. Both methods see the same releases per design.
    def draw(tag,n,b,width,scale):
        rng=np.random.default_rng(lib.seed(f'input-{op}-{tag}'))
        x=rng.integers(0,2,(n,16,g,width),dtype='uint8')[:,:b,:,:k].copy()
        center=tab[x@(1<<np.arange(k))]
        p=-np.expm1(-1/scale)
        y=center+rng.geometric(p,(n,16,g))[:,:b]-rng.geometric(p,(n,16,g))[:,:b]
        return x,y
    path=Path('tmp')/f'grid{os.getpid()}'
    paired=pool=='p'
    if paired:grid(path,sizes,states,mult,C,s,e,g)
    elif op=='having':
        # Suppression is applied to the noisy answer. Code 0 denotes absence.
        top=max(t,k)
        L=np.exp(-abs(np.arange(top+1)[None,:]-C[:,None])/s)
        r=np.exp(-1/s)
        L[:,0]=np.where(C>=t,r**(C-t+1)/(1+r),1-r**(t-C)/(1+r))
        L[:,1:]*=np.tanh(.5/s)
        L=np.tile(L[None],(g,1,1))
    else:
        path.write_text(('1 '+str(k)+'\n'+''.join(f'{u} {z[0]} {m}\n' for u,z,m in zip(C,states,mult)))*g)
    stages=[cpu()-start]; data={}
    for tag,n,B,sigma in [('pilot',P,b,s),('test',N,b,s),('null',N,6,s/eta)]:
        if tag=='null' and not claim:continue
        tm=cpu()
        x,y=draw(tag,n,B,16 if op=='bonus' else 6,sigma)
        stages.append(cpu()-tm)
        seed=lib.seed(f'score-{tag}-{op}')
        tm=cpu()
        if op=='having':
            z=lib.run(L,x,np.where(y<t,0,np.minimum(y,top)),seed,e)
        else:z=lib.evaluate(path,paired,e,s,seed,y,x)
        z=z[:,:,[0,-1]]
        stages.append(cpu()-tm)
        if tag=='null':data['null']=z[:,-1];continue
        if claim:data[tag+'power']=z
        data[tag]=z[:,[5,15] if op=='bonus' else [5]]
    if path.exists(): path.unlink()
    np.savez_compressed(out,**data,times=stages,effect=d/s)
    print(name,h,stages,flush=True)

if __name__=='__main__':
    if len(sys.argv)==1:
        for op,pool,k in reversed(list(menu())):
            for h in range(5,111,5):print(op,pool,k,h)
    else:
        op,pool,k,h=sys.argv[1:]
        assert (op,pool,int(k)) in menu() and int(h) in range(5,111,5)
        simulate(op,pool,int(k),int(h))
