"""Cross input width, score and release threshold on fixed groups of public rows."""
import os,sys,json,io,csv,zipfile,hashlib,collections
from pathlib import Path
from time import process_time as cpu
import numpy as np
from scipy.special import rel_entr
from scipy.stats import binom,t
import duckdb
import scores as lib
P,N,G,B=1536,3072,8,32
TH=[0,13,14,15,16]
OPS=['retail','click']
K=range(1,7)
def extract():
    ret=json.loads(Path('../../sql-choice/round-2/planning/retail/pools.json').read_text())
    pools={'retail':[(str(hr),[r[0] for r in batch]) for hr,_,batch,*_ in ret]}
    with zipfile.ZipFile(Path(os.environ['D'])/'553.zip') as z:
        f=csv.reader(io.TextIOWrapper(z.open('e-shop clothing 2008.csv')),delimiter=';')
        next(f)
        c=collections.defaultdict(list)
        for i,r in enumerate(f):c[tuple(map(int,r[:3]))+(r[7],)].append(i)
        assert i+1==165474
    pools['click']=[(str(key),v) for key,v in sorted(c.items()) if 10<=len(v)<=22][:G]
    for op,groups in pools.items():
        assert len(groups)==G
        ids=[rid for g,l in groups for rid in l]
        assert len(set(ids))==len(ids)
        print(op, [len(l) for g,l in groups])
    Path('pools.json').write_text(json.dumps(pools))
def rows(op,k):
    groups=json.loads(Path('pools.json').read_text())[op]
    F=np.array([len(l)-k for g,l in groups],dtype=np.int64)
    return [(g,rid,max(-1,j-int(F[g]))) for g,(_,l) in enumerate(groups) for j,rid in enumerate(l)],F

def release_sql(op,k,x):
    public,F=rows(op,k)
    con=duckdb.connect(config={'threads':1})
    con.execute('create table public_rows(g integer, rid bigint, bitpos integer)')
    con.executemany('insert into public_rows values (?,?,?)',public)
    m=x@(1<<np.arange(k))
    def calc(mask):
        calls=np.repeat(np.arange(mask.size//G),G)
        con.register('requested',{'trial_call':calls,'g':np.arange(mask.size)%G,'mask':mask.ravel()})
        sql='''select trial_call,g,count(*) as amount from public_rows join requested using(g)
                where bitpos < 0 or (mask >> greatest(0,bitpos)) & 1=1
                group by trial_call,g order by trial_call,g'''
        a=con.execute(sql).fetchnumpy()['amount'].reshape(mask.shape)
        con.unregister('requested')
        return a
    allm=np.repeat(np.arange(2**k),G).reshape(-1,G)
    assert np.all(calc(allm)==F+np.array([int(i).bit_count() for i in range(2**k)])[:,None])
    ans=calc(m)
    con.close()
    assert np.all(ans==F+x.sum(-1))
    return ans
def law(k,F,h,s=1.):
    j=np.arange(k+1)
    # Category 0 is censored. Each remaining code represents one centered
    # report, clamped at the extremes since Laplace tails are proportional.
    r=np.exp(-1/s)
    L=np.empty((G,k+1,k+2))
    L[:,:,1:]=r**np.abs(j[:,None]-j)
    d=h-F[:,None]-j
    L[:,:,0]=np.where(d<=0,r**(1-d)/(1+r),1-r**d/(1+r)) if h else 0.
    vis=1-L[:,:,0]@binom.pmf(j,k,.5)
    return L,vis
def score(op,k,h,x,y,tag):
    _,F=rows(op,k)
    L,vis=law(k,F,h)
    code=np.where((y<h) & (h>0),0,1+np.clip(y-F,0,k))
    val=lib.run(L,x,code,lib.seed(f'{tag}-{op}'),.5)
    return val[:,:,[0,2]],vis
def draw(op,k,tag,b,n):
    rng=np.random.default_rng(lib.seed(f'ja-suppression-{op}-{tag}'))
    x=rng.integers(0,2,(n,b,G,6),dtype='uint8')[...,:k].copy()
    if tag=='pilot':
        _,F=rows(op,k);p=1-np.exp(-1.)
        return x,F+x.sum(-1).astype('int64')+rng.geometric(p,x.shape[:3])-rng.geometric(p,x.shape[:3])
    import opendp.prelude as dp
    dp.enable_features('contrib')
    centers=release_sql(op,k,x)
    s=2. if tag=='null' else 1.
    meas=dp.m.make_laplace(dp.vector_domain(dp.atom_domain(T=int)),dp.l1_distance(T=int),scale=s)
    assert abs(meas.map(1)-1/s)<1e-9
    y=np.asarray(meas(centers.ravel().tolist()),dtype='int64').reshape(centers.shape)
    return x,y
def first(v):
    hit=np.flatnonzero(v)
    return int(hit[0])+1 if hit.size else B+1
def kl(a,b=.8):return rel_entr(a,b)+rel_entr(1-a,1-b)
def work(op,k,tag):
    st=cpu()
    n=P if tag=='pilot' else N
    x,y=draw(op,k,tag,6 if tag=='null' else B,n)
    gen=cpu()-st
    out={}
    for h in TH:
        z,vis=score(op,k,h,x,y,tag)
        out[str(h)]=z.mean(0) if tag=='pilot' else z
    np.savez_compressed(f'out/{tag}-{op}-{k}.npz',**out,cpu=[gen,cpu()-st-gen])
    print(tag,op,k,gen,cpu()-st-gen,flush=True)
def select():
    book={}
    for op in OPS:
        for h in TH:
            a=[]; visibility=[]
            for k in K:
                with np.load(f'out/pilot-{op}-{k}.npz') as z:a.append(z[str(h)])
                L,vis=law(k,rows(op,k)[1],h)
                visibility.append(float(vis.mean()))
            prob=np.array(a)
            valid=(prob>=.8)&(P*kl(prob)>=np.log(2*len(K)*B/.05))
            sel=[]
            for i in range(2):
                b,k=min((first(valid[k-1,:,i]),k) for k in K)
                sel.append([b,k] if b<=B else [None,None])
            rule=int(np.argmax(np.asarray(visibility)*np.array(list(K))))+1
            book[f'{op}{h}']=dict(choices=sel,heuristic=rule,vis=visibility)
    Path('frozen.json').write_text(json.dumps(book,indent=2))
    print('FROZEN',[(op,q['choices'],q['heuristic']) for op,q in book.items()],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='inputs':extract()
    elif sys.argv[1]=='freeze':select()
    else:work(sys.argv[2],int(sys.argv[3]),sys.argv[1])
