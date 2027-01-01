from having import *
from hashlib import sha256
np.set_printoptions(precision=4)
labels=['Nested','Adaptive']
def pct(x):return '%.1f'%(x*100)
def bfmt(n):return str(n) if n<=B else '>32'
def fmt(q):return '%s[%s,%s]'%tuple(map(bfmt,q))
# simultaneous family across coverage of all power curves
nb=2*len(OPS)*len(TH)*len(K)*B
def band(p):
    z=(N*kl(p)<=np.log(2*nb/.05))
    return (first(p>=.8),first((p>=.8)|z),first((p>=.8)&~z))
def interval(delta):
    a=delta.mean();w=t.isf(.05/(2*120),len(delta)-1)*delta.std(ddof=1)/np.sqrt(len(delta))
    return (a,a-w,a+w)
def fi(d):return '%.2f[%.2f,%.2f]'%tuple(100*x for x in interval(d))
book=json.loads(Path('frozen.json').read_text())
fpr=[]; p80=[]; bench=[]; totals=[]
for op in OPS:
    null=[];alt=[]
    for tag,where,n in [('null',null,6),('alt',alt,B)]:
        for k in K:
            f=f'out/{tag}-{op}-{k}.npz'
            with np.load(f) as z:
                a=np.array([z[str(h)] for h in TH])
                assert a.shape==(len(TH),N,n,2)
                assert np.isfinite(a).all() and a.min()>=0 and a.max()<=1
                where.append(a)
    for j,h in enumerate(TH):
        key=op+str(h)
        conf=book[key]
        (r,k),(s,m)=conf['choices']
        u=conf['heuristic']
        Z=np.stack(alt,0)[:,j]
        p=Z.mean(1)
        if key == 'retail14':
            # Axes are candidate width minus one, call count minus one, score.
            print('Appendix D.5 Retail HAVING T=14 | six-call detection power',
                  f'| Preset + Nested (k=6) {p[5,5,0]:.2%}',
                  f'| PrivGauge + Nested (k={k}) {p[k-1,5,0]:.2%}',
                  f'| Adaptive (k={m}) {p[m-1,5,1]:.2%}')
            # The six-call family has two contrasts for each of ten settings.
            # Use paired trial indices and report differences in percentage points.
            score_label = 'scoring' if k == m else 'end-to-end'
            for label, delta in (
                ('planning', Z[k-1,:,5,0] - Z[5,:,5,0]),
                (score_label, Z[k-1,:,5,0] - Z[m-1,:,5,1]),
            ):
                gain = delta.mean()
                half = t.isf(.05/(2*20), len(delta)-1)*delta.std(ddof=1)/np.sqrt(len(delta))
                print(f'Appendix D.5 Retail HAVING T=14 | six-call {label} gain '
                      f'{100*gain:.2f} pp | paired 95% CI, 20 contrasts '
                      f'[{100*(gain-half):.2f}, {100*(gain+half):.2f}] pp')
        F=np.stack(null,0)[:,j,:,-1].mean(1)
        M=np.array([[band(p[a,:,i]) for i in (0,1)] for a in range(6)])
        L,U=M[k-1,0,1:]
        assert np.all((L<=M[k-1,0,0])&(M[k-1,0,0]<=U))
        print(key,'D',k,'res',r,'80',fmt(M[k-1,0]),'A',m,'res',s,'80',fmt(M[m-1,1]),
              'B1',fmt(M[0,0]),'B6',fmt(M[5,0]),'proxy',u,fmt(M[u-1,0]),'oracle',bfmt(M[:,0,0].min()))
        print('power6',pct(p[k-1,5,0]),pct(p[m-1,5,1]),'control6',pct(F[k-1,0]),pct(F[m-1,1]),
            'power reserved',pct(p[k-1,r-1,0]),pct(p[m-1,s-1,1]),'all-k',M[:,0,0],M[:,1,0])
        print('P16', [pct(l) for l in p[:,15,0]],'vs6',fi(Z[k-1,:,15,0]-Z[5,:,15,0]),'proxy',fi(Z[k-1,:,15,0]-Z[u-1,:,15,0]),'vsA',fi(Z[k-1,:,15,0]-Z[m-1,:,15,1]))
        print('reserveP',r,[pct(l) for l in p[:,r-1,0]],'vs6',fi(Z[k-1,:,r-1,0]-Z[5,:,r-1,0]),'vsproxy',fi(Z[k-1,:,r-1,0]-Z[u-1,:,r-1,0]),'vsA',fi(Z[k-1,:,r-1,0]-Z[m-1,:,r-1,1]))
        print('vis', [pct(l) for l in conf['vis']])
        fpr.append((F[k-1,0],F[m-1,1]))
        p80.append((p[k-1,r-1,0],p[m-1,s-1,1]))
        totals.append((r,s,M[k-1,0,0],M[m-1,1,0],M[5,0,0],M[u-1,0,0],M[:,0,0].min()))
M=np.array(totals)
print('reserve vsA, B80 vsA, width6, proxy and oracle, 33 means censored')
print(M)
for i,j in [(0,1),(2,3),(2,4),(2,5),(2,6)]:
    s=M[:,i]-M[:,j]
    print((i,j),'win tie loss',int((s<0).sum()),int((s==0).sum()),int((s>0).sum()))
print('minimum on reserved',np.min(p80,axis=0),'FPR on heldout min,max',np.min(fpr,axis=0),np.max(fpr,axis=0))
print('ok')
