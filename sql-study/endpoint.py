"""Independent six-call estimation on the same public groups as the detection study."""
from having import *
def work2(op,k,tag):
    n=P if tag=='pilot' else N
    x,y=draw(op,k,'pilot' if tag=='pilot' else 'endpoint',6,n)
    _,F=rows(op,k)
    z={}
    for h in TH:
        L,_=law(k,F,h)
        code=np.where((y<h)&(h>0),0,1+np.clip(y-F,0,k))
        z[str(h)]=np.stack([lib.run(L,x,code,lib.seed(f'{tag}-{op}'),h0/100)[:,-1,[0,2]] for h0 in range(5,111,5)])
    np.savez_compressed(f'out/{tag}-{op}-{k}.npz',**z)
    print(op,k,tag,flush=True)
def endpoint(a):
    y=np.minimum.accumulate(a,axis=0)
    L=y.sum(0)/20
    R=1-y[:20].sum(0)/20
    C=1-y[20]
    q=-np.diff(y,axis=0,prepend=1.,append=0.)
    grid=np.arange(23)/20
    for v,w in [(L,grid),(R,np.maximum(0,1-grid)),(C,grid<=1)]:assert np.allclose(v,np.tensordot(w,q,axes=1))
    return L,R,C
def all_scores(op,h,tag):
    out=[]
    for k in K:
        with np.load(f'out/{tag}-{op}-{k}.npz') as z:out.append(endpoint(z[str(h)]))
    return np.array(out)
def choose():
    return {op+str(h):(1+np.argmax(all_scores(op,h,'pilot')[:,0].mean(1),axis=0)).tolist() for op in OPS for h in TH}
def contrast(a):
    v=a.mean()
    d=a.std(ddof=1)*t.isf(.05/(2*80),N-1)/np.sqrt(N)
    return '%.4f[%.4f,%.4f]'%(v,v-d,v+d)
def summarize():
    E=json.loads(Path('chosen.json').read_text())
    assert choose()==E
    D=json.loads(Path('../round-1/frozen.json').read_text())
    for op in OPS:
        for h in TH:
            a=all_scores(op,h,'endpoint')
            key=op+str(h)
            j,m=[k-1 for k in E[key]]
            i,d=[p[1]-1 for p in D[key]['choices']]
            L=a[:,0]; l=L[j,:,0];b=L[m,:,1]
            print(key,'D',i+1,d+1,'E',j+1,m+1,'PrivGauge vs A',*(f'{v.mean():.4f}' for v in [l,b]),'gain',contrast(l-b),'E-D',contrast(l-L[i,:,0]),'E-6',contrast(l-L[-1,:,0]))
            print('risk,coverage',key,a[j,1:,:,0].mean(1),a[m,1:,:,1].mean(1),'all N',np.round(L[:,:,0].mean(1),4),'A',np.round(L[:,:,1].mean(1),4))
    print('ok')
if __name__=='__main__':
    if sys.argv[1]=='choose':Path('chosen.json').write_text(json.dumps(choose()))
    elif sys.argv[1]=='summary':summarize()
    else:work2(sys.argv[2],int(sys.argv[3]),sys.argv[1])
