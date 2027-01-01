"""Matched simulated experiments on finite SQL aggregate channels."""
import itertools as it
import os
import sys
from math import comb, prod
from pathlib import Path
import duckdb
import numpy as np
import scores as lib


def template(task, index):
    # The test compares centered outputs. Ten anchors, repeated candidate IDs
    # and clipped weights suffice to reproduce the complete center arrays.
    base = index * 100
    anchor = [(base + i, i) for i in range(10)]
    rows = [(base + 10 + i, 10 + i//2) for i in range(12)]
    if task == "sm":
        anchor = [(row, 1) for row, _ in anchor]
        rows = [(row, 2) for row, _ in rows]
    return {"anchors": anchor, "rows": rows}


def design(query,groups,k,paired=False):
    import sqlglot as sg
    from sqlglot import exp
    a=sg.parse_one(query)
    assert len(a.expressions)==2 and a.args['group'].expressions[0].sql()=='g'
    fn=a.expressions[1]
    assert isinstance(fn,(exp.Count, exp.Sum))
    is_sum=isinstance(fn,exp.Sum)
    distinct=isinstance(fn.this,exp.Distinct)
    having=a.args.get('having')
    if having:
        assert not distinct and not is_sum and having.this.sql()=='COUNT(*) >= 13'
    selected=[]
    if is_sum:
        assert fn.this.sql()=='w'
    elif distinct:
        assert fn.this.sql()=='DISTINCT uid'
    else: assert fn.this.sql()=='*'
    for group in groups:
        anchor=group['anchors']
        used={t[1] for t in anchor}
        seen={i for i,v in anchor}
        by={}
        for i,v in group['rows']:
            if i in seen:continue
            seen.add(i)
            if distinct and v in used:continue
            key=v if (distinct or is_sum) else 1
            by.setdefault(key,[]).append((i,v))
        if is_sum:
            w=max(v for v in by if len(by[v])>=k)
            cand=by[w][:k]
        elif distinct:
            d=2 if paired else 1
            cand=[t for val in by.values() if len(val)>=d for t in val[:d]][:k]
        else:cand=by[1][:k]
        assert len(cand)==k
        selected.append((anchor,cand))
    return selected
def verify(task,k):
    sql={'ct':'COUNT(*)','hv':'COUNT(*)','sm':'SUM(w)','di':'COUNT(DISTINCT uid)','new':'COUNT(DISTINCT uid)'}
    if task in ['sq','tiny']:
        F=2 if task=='tiny' else 10
        return [k],np.array([(F+j)**2-F*F for j in range(k+1)]),2*(F+k)-1
    paired=task=='di'
    vals=sql[task]
    stmt=f'SELECT g, {vals} FROM lines GROUP BY g'+(' HAVING COUNT(*) >= 13' if task=='hv' else '')
    sizes=[2]*(k//2) if paired else [k]
    C=list(it.product(*(range(n+1) for n in sizes)))
    mu=np.array([sum(x>0 for x in z) if paired else z[0]*(2 if task=='sm' else 1) for z in C])
    db=duckdb.connect(config={'threads':1})
    groups=[template(task, i) for i in range(8)]
    sel=design(stmt,groups,k,paired)
    assert len(sel)==8
    db.execute('create or replace table u(g int, bitno int, uid bigint, w bigint)')
    db.executemany('insert into u values(?,?,?,?)',[(g,-1 if j<len(A) else j-len(A),v,v) for g,(A,P) in enumerate(sel) for j,(i,v) in enumerate(A+P)])
    obs=db.execute(f'with inputs as (select i,g,uid,w from range({2**k}) t(i) cross join u where bitno=-1 or ((i >> greatest(bitno,0)) & 1)=1) select i,g,{vals} from inputs group by i,g order by i,g').fetchnumpy()
    Y=np.asarray(list(obs.values())[-1]).reshape(2**k,8)
    want=np.array([sum(bool(i & (3<<(2*j))) for j in range(k//2)) if paired else bin(i).count("1")*(2 if task=='sm' else 1) for i in range(2**k)])
    assert np.all(Y-Y[0]==want[:,None])
    if task=='hv':assert np.all((Y>=13)==(want[:,None]>=3))
    db.close()
    return sizes,mu,int(2 if task=='sm' else 1)
def mass(C,s,y,hidden):
    p=np.exp(-np.abs(y[...,None]-C)/s)*np.tanh(.5/s)
    if hidden:
        t=2-C
        r=np.exp(-1/s)
        p[y<3]=np.where(t<0,r**(-t)/(1+r),1-r**(t+1)/(1+r))
    return p
def grid(path,sizes,states,mult,C,s,e,G):
    k=sum(sizes)
    # Every integer report inside the center range is represented. Tails use endpoints.
    solver=lib.Pricer(sizes,states,mult,e)
    lines=[' '.join(map(str,[len(sizes),*sizes]))]+[f'{c} {sum(z)} {m}' for c,z,m in zip(C,states,mult)]
    first=[]
    for pooled in (False,True):
        if pooled and len(sizes)==1:lines+=first;continue
        if pooled:solver=lib.Pricer([k],[(j,) for j in range(k+1)],[comb(k,j) for j in range(k+1)],e)
        rows=[str(C[-1]+1)]
        for y in range(C[-1]+1):
            p=mult*np.exp(-np.abs(C-y)/s)
            if pooled:p=np.bincount([sum(z) for z in states],weights=p,minlength=k+1)
            f=list(solver.layers(p/p.sum(),32))
            assert len(f)<=64
            rows.append(str(len(f)))
            rows.extend(' '.join(map(str,[w,b,*v])) for w,b,v in f)
        if not pooled:first=rows
        lines+=rows
    path.write_text(('\n'.join(lines)+'\n')*G)
def simulate(task,k,lo,hi,G=8):
    sizes,C,d=verify(task,k)
    states=list(it.product(*(range(t+1) for t in sizes)))
    mult=np.array([prod(comb(a,b) for a,b in zip(sizes,z)) for z in states])
    ratios=np.array([1.,1.25,1.5])
    N=640; B=16 if task in ('ct','tiny') else 6
    seed=lib.seed(f'public-aggregate-{task}-{k}-{G}')
    rng=np.random.default_rng(seed)
    x=rng.integers(0,2,(len(ratios)*N,B,G,k),dtype='uint8')
    j=x.sum(-1).astype(int)
    if len(sizes)==1:mu=C[j]
    else:mu=(x.reshape(*j.shape,-1,2).sum(-1)>0).sum(-1)
    tol=np.repeat(ratios,N)[:,None,None]*d
    prob=-np.expm1(-1/tol)
    y=mu+rng.geometric(prob,mu.shape)-rng.geometric(prob,mu.shape)
    hidden=task=='hv'
    if hidden:y=np.maximum(2,y)
    likelihood=np.array([np.log(mass(C,d*r,y,hidden)@(mult/2**k)).sum(-1).cumsum(-1) for r in ratios])
    idx=np.array([1,5,15] if B==16 else [5])
    fit=(likelihood[2][:,idx]>likelihood[0][:,idx]).astype(int)*2
    known=np.repeat(np.arange(3),N)
    for h in range(lo,hi+1,2):
        dest=Path('outputs')/f'{task}{k}g{G}-{h}.npz'
        if dest.is_file():continue
        e=h/100
        rr=[]
        for i,r in enumerate(ratios):
            s=r*d
            subset=np.flatnonzero((known==i)|(i!=1))
            if hidden:
                probs=mass(C,s,np.arange(max(3,k)+1),True).T
                L=np.tile(probs[None,:,:],(G,1,1))
                t=lib.run(L,x[subset],np.clip(y[subset],2,max(k,3)),seed,e)[:,idx]
                t=t[:,:,[0,0,2]]
            else:
                path=Path('tmp')/f'{os.getpid()}.grid'
                grid(path,sizes,states,mult.tolist(),C,s,e,G)
                t=lib.evaluate(path,True,e,s,seed,y[subset],x[subset])[:,idx]
                if len(sizes)==1:assert np.max(abs(t[:,:,0]-t[:,:,1]))<1e-9
                t=t[:,:,[0,2,3]]
            z=np.zeros((len(x),len(idx),3))
            z[subset]=t
            rr.append(z)
        rr=np.array(rr)
        assert np.all(np.isfinite(rr)) and rr.min()>=-1e-9 and rr.max()<=1+1e-9
        trials=np.arange(len(x))[:,None]; time=np.arange(len(idx))
        out=np.stack([rr[0],rr[fit,trials,time],rr[known[:,None],trials,time]],axis=-2)
        np.savez_compressed(dest.with_suffix('.part.npz'),r=out.reshape(3,N,len(idx),3,3),fit=fit.reshape(3,N,len(idx)),seed=seed)
        dest.with_suffix('.part.npz').rename(dest)
    print('complete',task,k,lo,hi,G,flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        raise SystemExit("Expected: study.py OPERATOR WIDTH START END GROUPS")
    task = sys.argv[1]
    k, lo, hi, G = map(int, sys.argv[2:])
    if task not in ("ct", "sm", "di", "new", "hv", "sq", "tiny"):
        raise ValueError(task)
    if not (k in (2, 4, 6) and G in (4, 8) and 2 <= lo <= hi <= 110 and not (lo%2 or hi%2)):
        raise ValueError("Unexpected plan or threshold range")
    for name in ("outputs", "tmp"):
        Path(name).mkdir(exist_ok=True)
    simulate(task, k, lo, hi, G)
