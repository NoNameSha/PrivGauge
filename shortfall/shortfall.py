"""Recompute Table 28 shortfall, overshoot and coverage, and 11 endpoint contrasts.

The two arguments point to the original read-only experiment rounds. Each round
has its SHA256SUMS, outputs/first_<name>_<level>.npz and tables/ metadata.
A key encodes one of 55 levels, in hundredths. The archived r entries are
conditional rejection probabilities with trial as the first index. Across the
levels of each trial we integrate out a single uniform tie draw.
"""
import argparse, csv, hashlib, io, json
from pathlib import Path
import numpy as np
from scipy.stats import t
from scipy.special import rel_entr

N = 1024
B = (1, 2, 4, 6, 8, 12, 16)
H = np.arange(2, 111, 2)
ALPHA = 0.05
SELF_FAMILY = 17 * len(B)
OTHER_FAMILY = 41 * 3 * 9
COV_FAMILY = 2 * 17 * len(B)

class Archive:
    def __init__(self, root):
        self.root = root
        self.keys = {}
        for line in (root / "SHA256SUMS").read_text().splitlines():
            sha, path = line.split(maxsplit=1)
            self.keys[str(Path(path))] = sha
    def read(self, path):
        blob = (self.root / path).read_bytes()
        if hashlib.sha256(blob).hexdigest() != self.keys[path]:
            raise ValueError(f"archive digest mismatch {path}")
        return blob
    def records(self, path):
        return list(csv.DictReader(io.StringIO(self.read(path).decode())))
    def survival(self, tag):
        arrays = []
        for hundredths in H:
            path = f"outputs/first_{tag}_{hundredths:03d}.npz"
            with np.load(io.BytesIO(self.read(path)),allow_pickle=False) as f:
                assert f['task'].item() == tag
                assert tuple(f['budgets']) == B
                assert abs(f['eps'].item() - hundredths/100) < 1e-12
                if not arrays:
                    methods, seed = tuple(f['methods']), int(f['seed'].item())
                assert methods[0] in ('WN','Nested') and methods[-1] == 'Adaptive'
                assert tuple(f['methods']) == methods and int(f['seed'].item()) == seed
                r = f['r']
                assert r.shape == (N, len(B), len(methods))
                assert np.all((0 <= r) & (r <= 1))
                arrays.append(r[:,:,[0,-1]].astype(np.float64))
        return np.minimum.accumulate(np.stack(arrays),axis=0)
    def plan(self, tag):
        # For the nonnegative product query, each increment is maximized
        # when all other rows are present. Derive it from the plan itself.
        plan = json.loads(self.read(f"plans/{tag}.json"))
        max_step = max(u*grp['R'] + v*grp['L'] - u*v for grp in plan['groups']
                       for u,v in grp['rows'])
        scale = plan['delta']
        assert max_step == plan['max_increment'] and 0 < max_step <= scale
        assert max_step/scale == plan['effective_eps']
        return max_step, scale

def paired(x, count):
    mean = x.mean()
    radius = t.ppf(1-ALPHA/(2*count),N-1) * x.std(ddof=1) / np.sqrt(N)
    return mean, mean-radius, mean+radius

def lower_coverage(miss):
    # For independent [0,1] trial variables the Bernoulli MGF dominates.
    # Invert P{sample mean <= x} <= exp[-N KL(x||q)] for q > x.
    if miss >= 1:
        return 0.
    lo, hi = miss, 1.
    for _ in range(60):
        q = (lo+hi)/2
        divergence = rel_entr(miss,q)+rel_entr(1-miss,1-q)
        if N*divergence > np.log(COV_FAMILY/ALPHA):
            hi=q
        else:
            lo=q
    return 1-hi

def from_join(archive):
    ref = {(row['plan'],int(row['B'])):row for row in archive.records("tables/summary.csv")}
    assert len(ref) == SELF_FAMILY
    # The column NAME_score records the score used for the mean bound in NAME.
    primary, = (key.removesuffix('_score') for key in next(iter(ref.values())) if key.endswith('_score'))
    for tag in dict.fromkeys(k[0] for k in ref):
        num,den = archive.plan(tag)
        theta = num/den
        z = archive.survival(tag)
        levels = H/100
        # Compute probabilities on the 56 endpoints, including zero.
        pmf = np.concatenate([(1-z[0])[None,:,:,:], z[:-1]-z[1:], z[-1:]])
        assert np.all(pmf>=0) and np.max(np.abs(pmf.sum(0)-1)) < 1e-12
        endpoints = np.r_[0.,levels]
        dot = lambda f: np.einsum('h,hnbm->nbm',f,pmf)
        loss = dot(np.maximum(theta-endpoints,0))
        excess = dot(np.maximum(endpoints-theta,0))
        miss = dot(np.r_[False,H*den>100*num])
        expect = dot(endpoints)
        # Cross-check by survival integration, using the final partial bin.
        widths = np.clip(theta-(H-2)/100,0,.02)
        other = theta-np.einsum('h,hnbm->nbm',widths,z)
        assert np.max(np.abs(loss-other))<2e-12
        assert np.max(np.abs(theta-loss+excess-expect))<2e-12
        assert np.max(np.abs(miss-z[np.where(H*den>100*num)[0][0]])) < 2e-12
        for j,b in enumerate(B):
            row = ref[tag,b]
            assert np.max(np.abs(expect[:,j,:].mean(0)-[float(row[primary]),float(row['Adaptive'])])) < 1e-9
            diff,lo,hi = paired(loss[:,j,1]-loss[:,j,0],SELF_FAMILY)
            output = dict(plan=tag,B=b,theta=theta,score=row[primary+'_score'],
                          gain=diff,lower=lo,upper=hi)
            for i,which in enumerate(['PrivGauge','A']):
                prob = miss[:,j,i].mean()
                output.update({which+'_R':loss[:,j,i].mean(),which+'_excess':excess[:,j,i].mean(),
                               which+'_coverage':1-prob,which+'_coverage_lo':lower_coverage(prob)})
            yield output

def from_other(archive):
    ref = {row['plan']:row for row in archive.records("tables/contrasts.csv")
           if row['B']=='6' and row['baseline']=='Adaptive' and row['section']=='Table9'}
    assert len(ref)==11
    for tag,row in ref.items():
        z = archive.survival(tag)
        x,y = .02*z[:,:,B.index(6),:].sum(axis=0).T
        diff,lo,hi = paired(x-y,OTHER_FAMILY)
        assert np.max(np.abs(np.array([diff,lo,hi])-[float(row[key]) for key in ['diff','lower','upper']])) < 1e-8
        yield dict(plan=tag,PrivGauge=x.mean(),A=y.mean(),gain=diff,lower=lo,upper=hi)

def save(path,rows):
    with open(path,'w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("selfjoin",type=Path)
    parser.add_argument("nonjoin",type=Path)
    args=parser.parse_args()
    joined = list(from_join(Archive(args.selfjoin)))
    rest = list(from_other(Archive(args.nonjoin)))
    save('shortfall.csv',joined)
    save('other.csv',rest)
    six = [r for r in joined if r['B']==6]
    for row in six:
        print(row['plan'], *(f'{row[k]:.6f}' for k in ['theta','PrivGauge_R','A_R','gain','lower','upper','PrivGauge_coverage','A_coverage']))
    for data in [six,joined]:
        print('Rows',len(data),'positive lower',sum(r['lower']>0 for r in data))
        for key in ['PrivGauge_R','A_R','gain','lower','PrivGauge_coverage','A_coverage','PrivGauge_coverage_lo','A_coverage_lo','PrivGauge_excess','A_excess']:
            q=[r[key] for r in data]
            print(key,'min %.8f avg %.8f max %.8f'%(min(q),np.mean(q),max(q)))
    print('Other endpoint gains')
    for row in rest:
        print(row['plan'], *(f'{row[k]:.6f}' for k in ['gain','lower','upper']))
    print('Statistical checks complete.')
if __name__ == '__main__':
    main()
