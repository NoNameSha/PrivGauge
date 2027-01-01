"""Check per-plan shortfall, coverage and 80% crossing bands on frozen SQL plans."""
import argparse
import io
from pathlib import Path

import numpy as np
from scipy.special import rel_entr

from shortfall import Archive, B, H, N, paired, save

ALPHA = .05
HORIZON = 16
TARGET = .8
SHARP = {'retail_repeat_paired', 'click_repeat_paired', 'retail_having',
         'click_having', 'retail_many', 'click_many', 'retail_sum'}


def limits(x, n, tails):
    """Round each limit outwards by returning the outer bisection endpoint."""
    x = np.asarray(x, dtype=float)
    assert np.all((x >= 0) & (x <= 1))
    cutoff = np.log(tails / ALPHA) / n

    def bisect(outer):
        inside = x
        for _ in range(56):
            mid = .5 * (inside + outer)
            div = rel_entr(x, mid) + rel_entr(1 - x, 1 - mid)
            inside, outer = (np.where(div <= cutoff, mid, inside),
                             np.where(div <= cutoff, outer, mid))
        return outer

    return bisect(np.zeros_like(x)), bisect(np.ones_like(x))


def crossing(p):
    hits = np.flatnonzero(p >= TARGET)
    return int(hits[0] + 1) if hits.size else '>16'


def check(recomputed, expected):
    np.testing.assert_allclose(recomputed, np.asarray(expected, dtype=float),
                               rtol=0, atol=2e-9)


def budgets(source, plans):
    # Keep the full correction from the original trial archive, including
    # controls, alternative scores, check runs and later budgets.
    rates = source.records('tables/rates.csv')
    index = {(q['task'], q['method'], int(q['B'])): q for q in rates}
    assert len(index) == len(rates) and 2 * len(rates) == 11328
    tails = 4 * len(rates)
    for plan in plans:
        tag = plan['plan']
        with np.load(io.BytesIO(source.read(f'artifacts/scores/{tag}.npz')),
                     allow_pickle=False) as z:
            names = z['methods'].tolist()
            fault = z['fault'][:, :HORIZON]
            control = z['control'][:, :HORIZON]
        n = len(fault)
        assert fault.shape == control.shape == (n, HORIZON, len(names))
        assert names == plan['methods'].split(' / ')
        assert names[0] in ('WN', 'Nested') and names[-1] == 'Adaptive'
        for j in (0, len(names) - 1):
            rows = [index[tag, names[j], b] for b in range(1, HORIZON + 1)]
            assert all(int(row['n']) == n for row in rows)
            for array, fields in ((control, ('fp', 'flo', 'fhi')),
                                  (fault, ('power', 'plo', 'phi'))):
                trial = array[:, :, j].astype(float)
                assert np.all((trial >= 0) & (trial <= 1))
                rate = trial.mean(axis=0)
                low, high = limits(rate, n, tails)
                for column, field in zip((rate, low, high), fields):
                    check(100 * column, [q[field] for q in rows])
            # On the simultaneous event, no budget earlier than the first
            # upper crossing has enough power. A lower crossing suffices.
            yield dict(plan=tag, method=names[j], trials=n, B80=crossing(rate),
                       earliest=crossing(high), latest=crossing(low))


def risks(archive, plans):
    reference = {(q['plan'], int(q['B']), q['method']): q
                 for q in archive.records('tables/bounds.csv')}
    sharp = [p for p in plans if p['engine'].startswith('OpenDP')]
    assert {p['plan'] for p in sharp} == SHARP
    comparisons = len(sharp) * len(B)
    for plan in sharp:
        tag = plan['plan']
        # The two scores use the same N trial blocks at each grid point.
        z = archive.survival(tag)
        mass = np.concatenate([1 - z[:1], z[:-1] - z[1:], z[-1:]])
        assert np.all(mass >= 0)
        check(mass.sum(0), 1)
        units = np.r_[0, H]
        expect = lambda f: np.einsum('h,hnbm->nbm', f, mass)
        risk = expect(np.maximum(100 - units, 0) / 100)
        miss = expect(units > 100)
        mean = expect(units / 100)
        check(risk, .02 * (1 - z[H <= 100]).sum(0))
        check(miss, z[H.tolist().index(102)])
        for i, b in enumerate(B):
            cov = 1 - miss[:, i, :].mean(0)
            floor, _ = limits(cov, N, 2 * comparisons)
            for j, method in enumerate((plan['methods'].split(' / ')[0], 'Adaptive')):
                ref = reference[tag, b, method]
                check(mean[:, i, j].mean(), ref['mean'])
                check(1 - cov[j], ref['over_one'])
            gain, lo, hi = paired(risk[:, i, 1] - risk[:, i, 0], comparisons)
            yield dict(plan=tag, B=b, PrivGauge=risk[:, i, 0].mean(),
                       Adaptive=risk[:, i, 1].mean(), gain=gain, lower=lo, upper=hi,
                       PrivGauge_coverage=cov[0], Adaptive_coverage=cov[1],
                       PrivGauge_lower=floor[0], Adaptive_lower=floor[1])


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions for archive validation.')
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('inversion', type=Path)
    args.add_argument('public_round3', type=Path)
    opts = args.parse_args()
    archive = Archive(opts.inversion)
    plans = [p for p in archive.records('tables/catalogue.csv') if p['section'] == 'Table 9']
    assert len(set(p['plan'] for p in plans)) == len(plans) == 11
    bands = list(budgets(Archive(opts.public_round3), plans))
    loss = list(risks(archive, plans))
    assert len(loss) == 49 and len(bands) == 22
    save('budget_bands.csv', bands)
    save('query_risk.csv', loss)
    print('All 16 power and control prefixes checked for 22 plan-score pairs.')
    print('Plan | PrivGauge B80 [limits] | Adaptive B80 [limits] | '
          'shortfalls | reduction [limits] | coverage (%)')
    for p in plans:
        name = p['plan']
        row = [name]
        for q in bands:
            if q['plan'] == name:
                row.append('{B80} [{earliest}, {latest}]'.format(**q))
        for q in loss:
            if q['plan'] == name and q['B'] == 6:
                row.append('{PrivGauge:.4f} {Adaptive:.4f}'.format(**q))
                row.append('{gain:.4f} [{lower:.4f}, {upper:.4f}]'.format(**q))
                row.append('%.2f %.2f' % (q['PrivGauge_coverage'] * 100,
                                          q['Adaptive_coverage'] * 100))
        print(' | '.join(row))
    print('Smallest simultaneous lower coverage limit (%)',
          100 * min(min(q['PrivGauge_lower'], q['Adaptive_lower']) for q in loss))
    print('Positive adjusted reductions', sum(q['lower'] > 0 for q in loss), 'of', len(loss))


if __name__ == '__main__':
    main()
