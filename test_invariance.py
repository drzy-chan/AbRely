"""Counterfactual isolation test for every held-out block and method.
No input or reference file is modified. Requires NumPy.
"""
from pathlib import Path
import csv
import numpy as np
import benchmark as bench
from core import check

ROOT=Path(__file__).resolve().parent


def run():
    source,_=bench.load()
    with (ROOT/'predictions.csv').open(encoding='utf-8-sig',newline='') as f:
        archived={(a['cohort'],a['split'],int(a['line'])):a for a in csv.DictReader(f)}
    blocks=comparisons=0
    for arm in bench.ARMS:
        rows=[r for r in source if arm=='wide' or r['log_length'] is not None]
        # A complete label inversion must not change any fold assignments.
        inverse=[dict(row,y=1-row['y'])for row in rows]
        for mode in bench.MODES:
            clean=list(bench.blocks(rows,mode))
            changed=list(bench.blocks(inverse,mode))
            check(len(clean)==len(changed),'Number of partitions changed')
            for (key,train,test),(other,tr,te) in zip(clean,changed):
                check(key==other and np.array_equal(tr,train) and np.array_equal(te,test),'Splits depend on labels')
                # Flip all excluded labels, including omitted rows in double holdout.
                perturbed=[r if include else inverted for r,inverted,include in zip(rows,inverse,tr)]
                features,ids=bench.inputs(perturbed)
                labels=np.array([r['y']for r in perturbed],dtype=float)
                preds=bench.fit_block(features,ids,mode,tr,te,labels[tr])
                expected=[archived[arm,mode,rows[j]['line']] for j in np.flatnonzero(te)]
                blocks+=1
                for method,values in preds.items():
                    gold=[float(r[method])for r in expected]
                    np.testing.assert_allclose(values,gold,rtol=1e-7,atol=1e-8,
                                               err_msg=f'{arm}/{mode}/{key}/{method}')
                    comparisons+=len(values)
                if key==clean[0][0]:
                    try:
                        bench.fit_block(features,ids,mode,tr,te,labels)
                    except ValueError:
                        pass
                    else:
                        raise RuntimeError('The model accepted non-training labels')
    check(blocks==809 and comparisons==19908,'Isolation test scope')
    print(f'PASS: {blocks} partitions, {comparisons} predictions unchanged with excluded labels flipped.')


if __name__=='__main__':
    run()
