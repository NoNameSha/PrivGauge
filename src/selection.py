"""Pilot selection, independent OpenDP weighted holds, and serial online timing."""
from pathlib import Path
import ctypes as C
import os
import json, sys, time, sqlite3
import numpy as np
import opendp.prelude as dp

dp.enable_features("contrib")
lib=C.CDLL(os.environ.get("WEIGHTED_EVAL",str(Path(__file__).resolve().parent/"weighted_eval.so")))
ptr=C.c_void_p
lib.start_score.argtypes=[C.c_char_p,C.c_char_p,C.c_int]
lib.start_score.restype=ptr
lib.drop_score.argtypes=[ptr]
lib.drop_score.restype=None
lib.evaluate.argtypes=[ptr,C.c_int,ptr,C.c_uint64,C.c_int,ptr]
lib.evaluate.restype=None
lib.validate.argtypes=[ptr,ptr,C.c_int]
lib.validate.restype=None
SCORES=['Adaptive','Nested','WN']
SETS=['Beijing','Retail','Click']

class Score:
    def __init__(self,stem,method):
        self.method=method
        self.p=lib.start_score(str(stem).encode(),str(stem.parent/"caps.txt").encode(),method)
    def close(self):
        lib.drop_score(self.p)
    def run(self,block,seed):
        assert block.dtype==np.int64 and block.flags.c_contiguous
        y=np.empty(len(block),dtype=float)
        lib.evaluate(self.p,self.method,block.ctypes.data,seed,len(y),y.ctypes.data)
        return y

class Data:
    def __init__(self,folder,name,tag):
        self.name=name
        self.stem=folder/(name+'-'+tag)
        self.seed=830000+10000*SETS.index(name)
        self.spec=json.loads((folder/(name+'.json')).read_text())
        self.P=json.loads((folder/(name+'-menu.json')).read_text())[tag]
        self.G=len(self.P)
        self.groups=self.spec["groups"]
        self.centers=np.array([[q['other'],q['L']-sum(p),q['R']-24] for p,q in zip(self.P,self.groups)],dtype=np.int64)
        self.W=np.array(self.P,dtype=np.int64)
        assert self.W.shape==(self.G,24)
    def masks(self,n,seed):
        return np.random.default_rng(self.seed+seed).integers(0,2**24,size=(n,16,self.G),dtype=np.int64)
    def exact(self,x):
        y=np.empty(x.shape,dtype=np.int64)
        for i,(c,l,r) in enumerate(self.centers):
            mask=x[:,:,i].reshape(-1,1)
            bits=(mask>>np.arange(24,dtype=np.int64))&1
            y[:,:,i]=(c+(l+bits@self.W[i])*(r+bits.sum(1))).reshape(y.shape[:2])
        return y
    def blocks(self,n,stage):
        # All policies using the same plan share the releases. Different plans
        # have the same masks but independent OpenDP noise in validation.
        x=self.masks(n,stage)
        a=self.exact(x)
        z=np.stack((a,x),axis=-1)
        obj=Score(self.stem,1)
        lib.validate(obj.p,z.ctypes.data,a.size)
        obj.close()
        scale=2*self.spec['delta' if stage==2 else 'A']
        if stage==0:
            rng=np.random.default_rng(self.seed+3)
            p=-np.expm1(-1/scale)
            y=a+rng.geometric(p,size=a.shape)-rng.geometric(p,size=a.shape)
        else:
            mech=dp.m.make_laplace(dp.vector_domain(dp.atom_domain(T="i64")),dp.l1_distance(T="i64"),scale=float(scale))
            y=np.array([mech(row) for row in a.reshape(-1,self.G).tolist()],dtype=np.int64).reshape(a.shape)
        z[:,:,:,0]=y
        return z

    def live(self,method,n=12):
        # One SQL vector from a prepared background and one mask per group.
        db=sqlite3.connect(':memory:')
        db.execute("CREATE TABLE fixed(i INTEGER PRIMARY KEY, c INTEGER, l INTEGER, r INTEGER)")
        db.executemany("INSERT INTO fixed VALUES(?,?,?,?)",[(i,*map(int,g)) for i,g in enumerate(self.centers)])
        db.create_function("weighted",2,lambda i,u: sum(v for j,v in enumerate(self.P[i]) if (u>>j)&1),deterministic=True)
        db.create_function("present",1,int.bit_count,deterministic=True)
        values=",".join(f"({i},?)" for i in range(self.G))
        sql=f"WITH mask(i,u) AS (VALUES {values}) SELECT c+(l+weighted(i,u))*(r+present(u)) FROM fixed JOIN mask USING(i) ORDER BY i"
        def answer(b):return [r[0] for r in db.execute(sql,b)]
        xx=self.masks(5,69)
        assert np.array_equal(self.exact(xx).reshape(-1,self.G),[answer(v) for v in xx.reshape(-1,self.G).tolist()])
        measure=dp.m.make_laplace(dp.vector_domain(dp.atom_domain(T="i64")),dp.l1_distance(T="i64"),scale=float(2*self.spec["A"]))
        scorer=Score(self.stem,method)
        rows=[]
        for i in range(-1,n):
            begin=time.perf_counter_ns()
            x=self.masks(1,700+i)
            y=np.array([measure(answer(b)) for b in x[0].tolist()],dtype=np.int64)
            obs=np.stack((y[None],x),axis=-1)
            after=time.perf_counter_ns()
            scorer.run(obs,self.seed+i+800)
            stop=time.perf_counter_ns()
            if i>=0: rows.append([(after-begin)*1e-6,(stop-after)*1e-6,(stop-begin)*1e-6])
        scorer.close()
        db.close()
        return rows

def run(folder,name,tag,stage):
    d=Data(folder,name,tag)
    n=[512,4096,2048][stage]
    t=time.process_time()
    obs=d.blocks(n,stage)
    generation=time.process_time()-t
    costs=[]
    results=[]
    for idx,label in enumerate(SCORES):
        begin=time.process_time()
        tester=Score(d.stem,idx)
        prep=time.process_time()-begin
        begin=time.process_time()
        y=tester.run(obs,d.seed+300+stage)
        sec=time.process_time()-begin
        tester.close()
        print(name,tag,stage,label,n,prep,sec,flush=True)
        results.append(y)
        costs.append(dict(setup_s=prep,score_s=sec))
    np.savez(str(d.stem)+f".{stage}.npz",decisions=np.stack(results,axis=1),masks=obs[:,:,:,1],reports=obs[:,:,:,0])
    Path(str(d.stem)+f".{stage}.json").write_text(json.dumps(dict(generation=generation,methods=costs)))

def choose(folder):
    choices={}
    for name in SETS:
        opts=list(json.loads((folder/(name+'-menu.json')).read_text()))
        pilots=np.array([np.load(folder/(name+'-'+tag+'.0.npz'))['decisions'].mean(0) for tag in opts])
        choices[name]={m:opts[int(i)] for m,i in zip(SCORES,pilots.argmax(axis=0))}
    with (folder/'frozen.json').open("x") as out:json.dump(choices,out,indent=1)
    print(choices,flush=True)

def latency(folder):
    frozen=json.loads((folder/"frozen.json").read_text())
    data={}
    for name,m in frozen.items():
        data[name]={}
        for i,key in enumerate(SCORES):
            data[name][key]=Data(folder,name,m[key]).live(i)
    (folder/"times-weighted.json").write_text(json.dumps(data))

if __name__=="__main__":
    mode,folder=sys.argv[1],Path(sys.argv[2])
    if mode=="freeze":choose(folder)
    elif mode=="time":latency(folder)
    else:
        stage=int(mode)
        if stage>0:assert (folder/"frozen.json").exists()
        n,tag=sys.argv[3:5]
        run(folder,n,tag,stage)
