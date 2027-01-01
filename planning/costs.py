"""Recover joint pilot CPU charges and amortized evaluation process times."""
import os
from pathlib import Path
import numpy as np
from retail import ROOT, OPS
from trial import menu
from ast import literal_eval
pdir=Path(os.environ.get('PILOT','outputs'))
for op in OPS:
    # Parsing the final record keeps the clocks outside the audit observations.
    line=Path('logs',op+'.retail').read_text().strip().splitlines()[-1]
    val=literal_eval(line[line.index("{'verify_menu'"):])['verify_menu']
    cost=[val,val]
    for o,p,k in menu():
        if op!=o:continue
        for h in range(5,111,5):
            with np.load(pdir/f'{op}-{p}{k}-{h}.npz') as z:
                t=z['times']
                setup_pilot=float(sum(t[:3]))
                cost[1]+=setup_pilot
                if h==(10 if op=='bonus' else 50):cost[0]+=setup_pilot
    print(op,'joint detection / estimation preprocessing, CPU seconds',*(round(c,2) for c in cost))
    for path in sorted(ROOT.glob(op+'-*.npz')):
        with np.load(path) as z:
            a=z['times'][0]*1000/len(z['alt'])
            print(path.stem,'16 calls / both scores / both inversions, CPU ms',*(round(d,3) for d in (a[1]+a[2],a[3],a[4])))
