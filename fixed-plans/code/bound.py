import numpy as np,os,sys,ctypes as ct,hashlib,time,itertools,math
from pathlib import Path
from math import prod,comb,exp
from scipy.sparse import coo_matrix
from decimal import Decimal,ROUND_CEILING
P=Path(os.environ['R3'])
SRC=Path(os.environ['SRC'])
import grid_study as gs
import weighted
from scipy.optimize import linprog, OptimizeWarning
import warnings
warnings.filterwarnings('ignore',category=OptimizeWarning)
def seed(s):return int.from_bytes(hashlib.sha256(s.encode()).digest()[:6],'big')
def lp(*args,**kw):
    kw.update(options={'threads':1,'parallel':False})
    sol=linprog(*args,**kw)
    if sol.success:return sol
    for method,presolve in [('highs-ds',False),('highs-ipm',True),('highs-ipm',False)]:
        kw['method']=method
        kw['options'].update(presolve=presolve)
        sol=linprog(*args,**kw)
        if sol.success:return sol
    return sol
weighted.linprog=lp
# Use the same nine-decimal upward certificate at every null value.
class Pricer(weighted.Pricer):
    def __init__(self, sizes, states, mult, eps):
        self.upper = int((Decimal(str(eps)).exp() * weighted.V).to_integral_value(rounding=ROUND_CEILING))

        self.m = mult
        n = len(states)
        self.n = n
        index = dict(zip(states, range(n)))
        self.edges = []
        for i, z in enumerate(states):
            for a, k in enumerate(sizes):
                if z[a] < k:
                    j = index[z[:a] + (z[a] + 1,) + z[a + 1 :]]
                    self.edges.extend([(i, j), (j, i)])
        # Scale each outgoing flow variable by the multiplicity of its source.
        row = list(range(n)) * 2
        col = list(range(n)) + [n] * n
        data = [1.0] * n + [-1.0] * n
        for j, (a, b) in enumerate(self.edges):
            row.extend([a, b])
            col.extend([n + 1 + j] * 2)
            data.extend([-1.0, exp(eps) * mult[a] / mult[b]])
        self.mat = coo_matrix((data, (row, col)), shape=(n, n + 1 + len(self.edges))).tocsr()
        self.zeros = np.zeros(n)
        self.tail = np.zeros(len(self.edges))
        self.lps = 0


lib=ct.CDLL(str((Path(os.environ['BUILD'])/'cat.so').absolute()))
func=lib.categorical
func.argtypes=[ct.c_int]*5+[ct.c_double,ct.c_uint64]+[ct.c_void_p]*6
func.restype=None
def run(L,x,y,seed,e):
    n,b,g,k=x.shape;d=L.shape[2]
    assert L.shape==(g,k+1,d) and np.all(np.isfinite(L)) and L.min()>=0
    l=np.ascontiguousarray(np.maximum(L.transpose(0,2,1),1e-15),np.float64)
    code=np.ascontiguousarray(y,np.int32);assert code.min()>=0 and code.max()<d
    x=np.ascontiguousarray(x,np.uint8)
    c,t=gs.adaptive_cutoffs(g*b*k,e);r=np.zeros((n,b,3),np.float64)
    func(k,g,n,b,d,e,seed,*[v.ctypes.data for v in [l,code,x,c,t,r]])
    assert np.isfinite(r).all() and (r>=0).all() and (r<=1).all()
    return r
def censored(y,k,task):
    # y is already centered on the 10 fixed anchors. Codes are lossless for likelihoods up to common factors.
    exact=np.clip(y,0,k)+1
    if task.endswith('having'):
        return np.where(y>=6,exact,5+1+k+2)
    if task.endswith('top3'):
        assert y.shape[-1]==8
        ranks=np.argsort(-y,axis=-1,kind='stable')
        last=ranks[:,:,2:3]
        cut=np.take_along_axis(y,last,axis=-1)
        lt=np.arange(y.shape[-1])<last
        upper=cut-lt.astype(np.int16)
        selected=(y>cut)|((y==cut)&(np.arange(y.shape[-1])<=last))
        assert np.all(selected.sum(-1)==3)
        return np.where(selected,exact,np.clip(upper,-1,k+40)+1+k+2)
    return exact
def getlik(k,g):
    ys=np.arange(-1,k+41)[None,:]
    r=np.exp(-1.)
    arg=ys-np.arange(k+1)[:,None]
    pmf=np.exp(-np.abs(arg[:,:k+2]))
    cdf=np.where(arg<0,np.exp(arg)/(1+r),1-np.exp(-arg-1)/(1+r))
    return np.tile(np.concatenate([pmf,cdf],axis=1)[None,:,:],(g,1,1))
primary=['retail_repeat_paired','click_repeat_paired','retail_long_sn_paired','click_long_sn_paired','retail_having','click_having','retail_sn_having','click_sn_having','retail_many','click_many','retail_sum']
def native(task,n,b,arm='fault'):
    assert task in primary
    t=task.replace('_sn_','_sql_')
    ds=t.split('_')[0];sn='sql' in t
    k=6 if t.endswith(('new','paired')) or t=='self' else 12
    stem=ds+'_many' if not sn and t.endswith(('having','top3')) else t
    folder='median' if stem.endswith('_med') else 'artifacts'
    inp=np.load(P/folder/(stem+'.npz'))
    y=inp[arm][:n,:b];g=y.shape[2];assert y.shape==(n,b,g)
    if t.endswith('paired') or t=='self':
        x=inp[arm+'_mask'][:n,:b];sizes=[2,2,2];states=list(itertools.product(range(3),repeat=3))
        mult=[prod(comb(2,i) for i in state) for state in states]
        if t=='self':
            centers=[sum(i*i for i in state) for state in states];scale=3.
        else:
            scale=2.0000000186264538 if sn else 1.
            centers=[(2 if sn else 1)*sum(i>0 for i in state) for state in states]
            if sn:y=2*y.astype(np.int64)+1
        assert x.shape==(n,b,g,k)
        return x,y,scale,[(sizes,states,mult,centers,max(centers),6)]*g
    j=inp[arm+'_j'][:n]
    rng=np.random.default_rng(seed(t+arm))
    x=(rng.permuted(np.broadcast_to(np.arange(k),(*j.shape,k)),axis=-1)<j[...,None]).astype('uint8')[:,:b].copy()
    assert np.array_equal(x.sum(-1),j[:,:b])
    L=inp['train'] if 'train' in inp else getlik(k,g)
    if 'train' not in inp:y=censored(y,k,t)
    if sn:
        assert t.endswith('having')
        s=1.0000000093132269
        delta=(6-np.arange(k+1))/s
        cdf=np.where(delta<=0,.5*np.exp(delta),1-.5*np.exp(-delta))
        L[:,:,:k+2]=np.exp(-np.abs(np.arange(-1,k+1)[None,:]+.5-np.arange(k+1)[:,None])/s)
        L[:,:,k+8]=cdf
    return x,y,L,None
def generate(path,lists,scale,e):
    tab={}
    with path.open('w') as out:
        for sizes,states,mult,centers,steps,depth in lists:
            k=sum(sizes);centers=np.asarray(centers,dtype=np.int64)
            totals=np.asarray(list(map(sum,states)),int)
            print(len(sizes),*sizes,file=out)
            for c,z,h in zip(centers,totals,mult):print(c,z,h,file=out)
            if not depth:continue
            key=(tuple(sizes),tuple(centers-centers[0]),steps,depth)
            if key not in tab:
                lines=[]
                for pooled in (False,True):
                    wc,cc=time.monotonic_ns(),time.process_time_ns()
                    chunk=len(lines)
                    if pooled:solve=Pricer([k],[(i,) for i in range(k+1)],[comb(k,i) for i in range(k+1)],e)
                    else:solve=Pricer(list(sizes),[tuple(z) for z in states],list(map(int,mult)),e)
                    lines.append(str(steps+1))
                    for center in np.linspace(centers[0],centers[-1],steps+1):
                        p=np.array(mult)*np.exp(-np.abs(centers-center)/scale)
                        if pooled:p=np.bincount(totals,weights=p,minlength=k+1)
                        layers=list(solve.layers(p/p.sum(),depth))
                        lines.append(str(len(layers)))
                        for score,cap,inc in layers:lines.append(' '.join(map(str,[score,cap,*inc])))
                    elapsed,cpus=time.monotonic_ns()-wc,time.process_time_ns()-cc
                    with (Path('timing')/(path.name+'.tsv')).open('a') as timings:
                        print('Totals' if pooled else 'WN',e,steps+1,sum(len(line)+1 for line in lines[chunk:]),elapsed,cpus,sep='\t',file=timings)
                tab[key]='\n'.join(lines)+'\n'
            out.write(tab[key])

def job(task,lo,hi,n,b,step=2,tag='first'):
    from plansjoin import TASKS,load
    if task in TASKS:x,y,s,l=load(task,n,b)
    else:x,y,s,l=native(task,n,b)
    assert x.shape[:3]==y.shape and x.shape[:2]==(n,b) and np.all(x<=1)
    x=np.ascontiguousarray(x,dtype=np.uint8);y=np.ascontiguousarray(y)
    start=time.monotonic()
    lpplan=l is not None and l[0][-1]>0
    m=['WN','Totals','Nested','Adaptive'] if lpplan else ['Nested','OneInterval','Adaptive']
    budgets=[i for i in [1,2,4,6,8,12,16] if i<=b]
    ix=np.array(budgets)-1
    st=seed(task+'-shared')
    print(task,lo,hi,n,b,step,tag,m,flush=True)
    for h in range(lo,hi+1,step):
        e=h/100.
        file=Path(f'outputs/{tag}_{task}_{h:03}.npz')
        if file.exists():continue
        grid=Path(f'grids/{task}_{h:03}.grid')
        if l is None:r=run(s,x,y,st,e)
        else:
            if not grid.exists():
                gt=grid.with_suffix('.part'+str(os.getpid()))
                generate(gt,l,s,e)
                gt.rename(grid)
            r=gs.evaluate(grid,lpplan,e,s,st,y,x)[:,:,:len(m)]
        assert np.isfinite(r).all() and r.min()>=-1e-10 and r.max()<=1.00000001,(r.min(),r.max())
        r=np.clip(r[:,ix],0,1)
        tmp=file.with_suffix('.tmp.npz')
        np.savez(tmp,r=r,methods=m,budgets=budgets,eps=e,task=task,seed=st)
        tmp.rename(file)
        print(task,e,'seconds',round(time.monotonic()-start,2),'budgets',budgets,flush=True)
if __name__=='__main__':job(sys.argv[1],*list(map(int,sys.argv[2:7])),sys.argv[7])

