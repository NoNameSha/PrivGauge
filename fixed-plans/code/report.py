"""Primary endpoints and their paired contrasts. All trials share prefixes."""
from pathlib import Path
import numpy as np
import pandas as pd
import bound
from shortfall import B, H, N, paired, OTHER_FAMILY, SELF_FAMILY, lower_coverage
from plansjoin import TASKS, get
from risk import limits

def read(plan):
    values = []
    common = None
    for h in H:
        file = Path("outputs") / f"first_{plan}_{h:03d}.npz"
        with np.load(file,allow_pickle=False) as data:
            assert data["task"].item() == plan and tuple(data["budgets"]) == B
            assert int(data["seed"]) == bound.seed(plan + "-shared")
            assert abs(data["eps"].item() - h/100) < 1e-12
            methods = tuple(data["methods"].tolist())
            if common is None:
                common = methods
            assert methods == common and methods[0] in ("WN","Nested") and methods[-1] == "Adaptive"
            rates = data["r"]
            assert rates.shape == (N,len(B),len(methods))
            assert np.all((rates >= 0) & (rates <= 1))
            values.append(rates)
    return methods, np.minimum.accumulate(values,axis=0)

def report(plan):
    methods, z = read(plan)
    endpoint = z.sum(axis=0)*.02
    mass = np.concatenate([1-z[:1], z[:-1]-z[1:], z[-1:]],axis=0)
    assert np.all(mass >= 0)
    np.testing.assert_allclose(mass.sum(axis=0),1,rtol=0,atol=2e-12)
    integrate = lambda f: np.einsum('h,hnbm->nbm',f,mass)
    levels = np.r_[0.,H/100]
    np.testing.assert_allclose(integrate(levels),endpoint,rtol=0,atol=2e-12)
    is_join = plan in TASKS
    sharp = "_sn_" not in plan
    if sharp:
        if is_join:
            description,_,_,_ = get(plan)
            step,scale = description["max_increment"],description["delta"]
        else:
            step,scale = 1,1
        theta = step/scale
        loss = integrate(np.maximum(0,theta-levels))
        miss = integrate(np.r_[False,H*scale>100*step])
        excess = integrate(np.maximum(0,levels-theta))
        np.testing.assert_allclose(endpoint,theta-loss+excess,rtol=0,atol=2e-12)
    for j,budget in enumerate(B):
        record = dict(plan=plan,B=budget,score=methods[0],family="join" if is_join else "nonjoin")
        for i,method in enumerate(methods):
            record[method] = np.mean(endpoint[:,j,i])
        record["PrivGauge"]=record[methods[0]]
        gain = endpoint[:,j,0]-endpoint[:,j,-1]
        record["gain"],record["lower"],record["upper"]=paired(gain,336 if is_join else OTHER_FAMILY)
        if sharp:
            record["theta"] = theta
            for key,i in [("PrivGauge",0),("Adaptive",-1)]:
                record[key+"_shortfall"] = loss[:,j,i].mean()
                record[key+"_overshoot"] = excess[:,j,i].mean()
                record[key+"_coverage"] = 1-miss[:,j,i].mean()
                if is_join:
                    record[key+"_coverage_limit"] = lower_coverage(miss[:,j,i].mean())
                else:
                    record[key+"_coverage_limit"] = float(limits(record[key+"_coverage"],N,2*49)[0])
            x = loss[:,j,-1]-loss[:,j,0]
            record["reduction"],record["reduction_low"],record["reduction_high"]=paired(x,SELF_FAMILY if is_join else 49)
        yield record

def main():
    table = pd.DataFrame(row for plan in TASKS+bound.primary for row in report(plan))
    assert len(table)==28*7 and len(table.dropna(subset=['theta']))==24*7
    table.to_csv('tables/fixed.csv',index=False)
    for label,group in table.groupby('family'):
        cells = group[group.B==6]
        print(label, len(cells), 'plans, six reports')
        print(cells[['PrivGauge','Adaptive','PrivGauge_shortfall','Adaptive_shortfall']].mean())
        print('Sharp losses available for',cells.theta.notna().sum(),'plans.')
    print("All endpoint and probability checks passed.")

if __name__ == '__main__':
    main()
