"""Independent statistical replay for the fixed-plan SQL comparisons and costs.

Run from a fresh output directory. See README.md for archive requirements.
This stage does not query SQL services or regenerate original reports.
"""
import argparse
import io
import hashlib
import json
from pathlib import Path
import numpy as np
from shortfall import Archive, H, B, N, paired, save, OTHER_FAMILY

def validate(value, reference, eps=1e-8):
    if not np.isclose(value,float(reference),atol=eps,rtol=eps):
        raise ValueError(f"replay {value} disagrees with reference {reference}")

def grid(archive,plans,join):
    refs={(q['plan'],int(q['B']),q['method']):q
          for q in archive.records('tables/bounds.csv') if int(q['B']) in B}
    differences={(q['plan'],int(q['B']),q['baseline']):q
                 for q in archive.records('tables/contrasts.csv') if int(q['B']) in B}
    expected = len(refs)
    family = 336 if join else OTHER_FAMILY
    records, comparisons = [], []
    for name in plans:
        for h in H:
            path=f'outputs/first_{name}_{h:03d}.npz'
            with np.load(io.BytesIO(archive.read(path)),allow_pickle=False) as z:
                assert str(z['task'].item())==name and tuple(z['budgets'])==B
                validate(z['eps'].item(),h/100)
                if h==2:
                    seed,methods=z['seed'].item(),tuple(z['methods'].tolist())
                    shape=(N,len(B),len(methods))
                    p=np.ones(shape)
                    avg=np.zeros(shape)
                    med=np.zeros(shape[1:])
                assert seed==z['seed'].item() and tuple(z['methods'])==methods
                r=z['r']
                assert r.shape==shape and np.all((0<=r)&(r<=1))
                new_p=np.minimum(p,r)
                # Integrate the endpoint distribution by assigning mass
                # to the last rejected grid value immediately before a miss.
                avg += ((h-2)/100)*(p-new_p)
                med += .02*(new_p.mean(0)>.5)
                p=new_p
                if h==102:
                    overshoot=p.mean(axis=0)
        avg += (H[-1]/100)*p
        for bindex,b in enumerate(B):
            for index,method in enumerate(methods):
                ref=refs[(name,b,method)]
                x=avg[:,bindex,index]
                validate(x.mean(),ref['mean'])
                validate(med[bindex,index],ref['median'])
                validate(overshoot[bindex,index],ref['Pr_L_gt_1' if join else 'over_one'])
                records.append(dict(plan=name,B=b,method=method,average=x.mean(),
                                    median=med[bindex,index],above_one=overshoot[bindex,index]))
                if index==0:
                    continue
                d,lo,hi=paired(avg[:,bindex,0]-x,family)
                ref=differences[(name,b,method)]
                for key,value in zip(('gain' if join else 'diff','lower','upper'),(d,lo,hi)):
                    validate(value,ref[key])
                comparisons.append(dict(plan=name,B=b,score=methods[0],baseline=method,
                                        gain=d,lower=lo,upper=hi))
    assert len(records)==expected and len(comparisons)==len(differences)
    tag='selfjoin' if join else 'other_sql'
    save(tag+'_endpoints.csv',records)
    save(tag+'_paired.csv',comparisons)
    print(tag, len(records),'endpoint cells and',len(comparisons),'paired contrasts checked')
    return records,comparisons

def plan_average(study,eligible,rows):
    for b in B:
        take=[row for row in rows if row['plan'] in eligible and row['B']==b]
        first={}
        for row in take:
            first.setdefault(row['plan'],row['method'])
        assert len(first)==len(eligible)
        primary=[row['average'] for row in take if first[row['plan']]==row['method']]
        baseline=[row['average'] for row in take if row['method']=='Adaptive']
        assert len(eligible)==len(primary)==len(baseline)
        yield dict(study=study,B=b,plans=len(eligible),PrivGauge=np.mean(primary),
                   Adaptive=np.mean(baseline),gain=np.mean(primary)-np.mean(baseline))

def costs(join,plans):
    ref={(r['plan'],r['method'],int(r['B'])):r for r in join.records('tables/costs.csv')}
    rss={(r['plan'],r['method']):r for r in join.records('tables/rss.csv')}
    out=[]
    for name in plans:
        for method in (['Nested','Adaptive'] if '_' in name else ['WN','Nested','Adaptive']):
            build_ns=0
            if method=='WN':
                for h in H:
                    path,=list((join.root/'timing').glob(f'{name}_{h:03d}.*.tsv'))
                    lines=join.read(str(path.relative_to(join.root))).decode().splitlines()
                    entries=[line.split('\t') for line in lines if line.startswith('WN\t')]
                    assert entries and all(abs(float(row[1])-h/100)<1.e-10 for row in entries)
                    build_ns += sum(int(row[-1]) for row in entries)
            traces=json.loads(join.read(f'timing/{name}-{method}.json'))
            assert [z['B'] for z in traces]==[2,6,16]
            for z in traces:
                assert z['method']==method and z['plan']==name and abs(z['err'])<=1.e-9
                raw=np.asarray(z['raw_trace_ns'])
                assert raw.shape==(21,2)
                wall,cpu=np.median(raw,axis=0)/1e6
                b=z['B']
                stats=dict(plan=name,method=method,B=b,wall_ms=wall,cpu_ms=cpu,
                           init_cpu=z['init_cpu'],MiB=z['payload']/(2**20),
                           extra_cpu_s=build_ns/1e9,
                           complete_cpu_s=build_ns/1e9+z['init_cpu']+cpu/1e3)
                for key in ['wall_ms','cpu_ms','init_cpu','MiB','extra_cpu_s','complete_cpu_s']:
                    validate(stats[key],ref[name,method,b][key])
                if b==6:
                    mem=rss[name,method]
                    diff=(int(mem['endKiB'])-int(mem['startKiB']))/1024
                    validate(diff,mem['rss_delta_MiB'])
                    stats.update(loaded_wall_s=float(mem['ready_wall_s'])+wall/1e3,
                                 resident_delta_MiB=diff)
                else:
                    stats.update(loaded_wall_s='',resident_delta_MiB='')
                out.append(stats)
    assert len(out)==len(ref)==144 and len(rss)==48
    save('costs.csv',out)
    print(len(out),'cost cells reconstructed from 21 traces each and',len(rss),'RSS differences')
    ranges=[]
    for method in ['Nested-count','Nested-mixed','WN','Adaptive']:
        def label(q):
            if q['method']=='Nested':
                return 'Nested-count' if '_' in q['plan'] else 'Nested-mixed'
            return q['method']
        rows=[row for row in out if row['B']==6 and label(row)==method]
        for key in ['complete_cpu_s','loaded_wall_s','resident_delta_MiB']:
            v=[row[key] for row in rows]
            ranges.append(dict(method=method,metric=key,minimum=min(v),maximum=max(v)))
    save('cost_ranges.csv',ranges)

def power(source,plans):
    runs={i:Archive(source/f'round-{i}') for i in (1,2,3)}
    rates={}
    for i in runs:
        for v in runs[i].records('tables/rates.csv' if i==3 else 'tables/curves.csv'):
            b=int(v['B'])
            if b>16 or (i==1 and v['tag']!='primary'):
                continue
            key=(i,v['task'],v['method'],b)
            if i==2:
                rates[key,v['arm']]=float(v['pct'])
            else:
                factor=100 if i==1 else 1
                rates[key,'fault']=factor*float(v['power'])
                rates[key,'control']=factor*float(v['fpr' if i==1 else 'fp'])
    records=[]
    additional=[]
    for plan in plans:
        tag=plan['plan']
        if tag in ('retail_groups','retail_filter','click_case'):
            which=3
            folder='coverage/artifacts/subset'
        elif plan['section'].endswith('archived') or plan['section']=='Table 9':
            which=3
            folder='artifacts/scores'
        elif tag.endswith(('_D','_S2')) or tag.startswith('both_'):
            which=2
            folder='artifacts/latest'
        else:
            which=1
            folder='artifacts/primary'
        archive=runs[which]
        if folder=='artifacts/scores':
            with np.load(io.BytesIO(archive.read(f'{folder}/{tag}.npz')),allow_pickle=False) as z:
                methods=z['methods'].tolist()
                fault,control=z['fault'],z['control']
        else:
            both=[]
            for arm in ('fault','control'):
                path=f'{folder}/{tag}.{arm}.npz'
                if folder=='coverage/artifacts/subset' and path not in archive.keys:
                    # Six subset files were not listed in the original SHA256SUMS.
                    # Preserve their discovery hashes and check every rate against
                    # the independently archived manifest-protected rate table.
                    raw=(archive.root/path).read_bytes()
                    additional.append(f'{hashlib.sha256(raw).hexdigest()}  {path}')
                else:
                    raw=archive.read(path)
                with np.load(io.BytesIO(raw),allow_pickle=False) as z:
                    assert z['task'].item()==tag and z['arm'].item()==arm
                    if not both:methods=z['methods'].tolist()
                    assert z['methods'].tolist()==methods
                    both.append(z['r'])
            fault,control=both
        assert fault.shape==control.shape and fault.shape[1]>=16
        assert np.all((0<=fault)&(fault<=1)) and np.all((0<=control)&(control<=1))
        p=fault[:,:16].mean(0)*100
        c=control[:,:16].mean(0)*100
        for i,m in enumerate(methods):
            for j in range(16):
                k=(which,tag,m,j+1)
                validate(p[j,i],rates[k,'fault'])
                validate(c[j,i],rates[k,'control'])
            crossed=np.flatnonzero(p[:,i]>=80)
            records.append(dict(plan=tag,method=m,n=len(fault),power6=p[5,i],control6=c[5,i],
                                B80=int(crossed[0]+1) if crossed.size else '>16'))
    save('power_and_calls.csv',records)
    if additional:
        Path('subset.sha256').write_text('\n'.join(additional)+'\n')
    print('Validated power and controls for',len(plans),'plans and',len(records),'plan/score pairs')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('selfjoin',type=Path)
    p.add_argument('nonjoin',type=Path)
    p.add_argument('public',type=Path)
    paths=p.parse_args()
    join=Archive(paths.selfjoin)
    other=Archive(paths.nonjoin)
    names=list(dict.fromkeys(row['plan'] for row in join.records('tables/summary.csv')))
    planlist=other.records('tables/catalogue.csv')
    main11={x['plan'] for x in planlist if x['section']=='Table 9'}
    assert len(names)==17 and len(planlist)==41 and len(main11)==11
    jer,jdiff=grid(join,names,True)
    oer,odiff=grid(other,[x['plan'] for x in planlist],False)
    averages=list(plan_average('selfjoin',names,jer))+list(plan_average('other',main11,oer))
    save('averages.csv',averages)
    for row in averages:
        print(row['study'],row['B'],'%.5f %.5f'%(row['PrivGauge'],row['Adaptive']))
    costs(join,names)
    power(paths.public,planlist)
    print('All fixed-plan replay checks complete.')

if __name__=='__main__':
    main()
