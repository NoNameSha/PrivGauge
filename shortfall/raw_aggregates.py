"""Additional OpenDP-model shortfalls for seven plans with a known sharp parameter.

See README.md for the release-model conditions. The script refuses other engines.
"""
import argparse
from pathlib import Path
import numpy as np
from shortfall import Archive, B, H, N, paired, save

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('nonjoin',type=Path)
    archive=Archive(parser.parse_args().nonjoin)
    target={r['plan'] for r in archive.records('tables/catalogue.csv')
            if r['engine'].startswith('OpenDP') and r['section']=='Table 9'}
    assert target=={'retail_repeat_paired','click_repeat_paired','retail_having',
                    'click_having','retail_many','click_many','retail_sum'}
    estimates=[]
    for name in sorted(target):
        z=archive.survival(name)
        # The reference model parameter is exactly 1 for these seven plans.
        loss=.02*(1-z[H<=100]).sum(0)
        miss=z[H.tolist().index(102)]
        assert np.all((0<=loss)&(loss<=1+1e-12))
        pmf=np.diff(-np.concatenate([np.ones_like(z[:1]),z,np.zeros_like(z[:1])]),axis=0)
        losses=np.maximum(0,1-np.r_[0,H]/100)
        assert np.allclose(loss,np.einsum('n,nibm->ibm',losses,pmf),atol=1e-12,rtol=0)
        assert np.allclose(miss,pmf[51:].sum(0),atol=1e-12,rtol=0)
        for j,b in enumerate(B):
            diff,lo,hi=paired(loss[:,j,1]-loss[:,j,0],len(target)*len(B))
            estimates.append(dict(plan=name,B=b,PrivGauge_R=loss[:,j,0].mean(),A_R=loss[:,j,1].mean(),
                                  gain=diff,lower=lo,upper=hi,PrivGauge_cov=1-miss[:,j,0].mean(),
                                  A_cov=1-miss[:,j,1].mean()))
    save('raw_aggregates.csv',estimates)
    six=[r for r in estimates if r['B']==6]
    for row in six:print(row)
    for sample in [six,estimates]:
        print(len(sample),'cells',sum(r['lower']>0 for r in sample),'positive lower limits')
        print('shortfall reduction (%)',100*sum(r['gain'] for r in sample)/sum(r['A_R'] for r in sample))
        for field in ['PrivGauge_R','A_R','gain','lower','PrivGauge_cov','A_cov']:
            v=[r[field] for r in sample]
            print(field,'mean',np.mean(v),'min',min(v),'max',max(v))
if __name__=='__main__':
    main()
