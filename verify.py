"""Re-run the appendix in a new temporary directory, then check data, splits and scores.

Does not write to the repository. The two optional workbook verifiers are separate.
"""
from __future__ import annotations
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
import csv
import json
import math
import tempfile
import hashlib

import numpy as np

import benchmark as bench
from core import check
import screen_candidates

ROOT = Path(__file__).resolve().parent


def records(p):
    with p.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))


def close(v, w):
    if v == w:
        return True
    try:
        return math.isclose(float(v), float(w), rel_tol=2.e-7, abs_tol=2.e-8)
    except (ValueError,TypeError):
        return False


def compare_files(source, dest):
    expected={'by_sample','candidate_inventory','history_control','metrics','partitions','predictions','reliability_bins','same_context','wide_strata'}
    check(expected=={p.stem for p in dest.glob('*.csv')},'Missing or unexpected result table')
    for name in sorted(expected):
        f=source/(name+'.csv')
        a, b = records(f), records(dest/f.name)
        check(len(a) == len(b), f.name)
        for i, (x, y) in enumerate(zip(a,b),2):
            check(x.keys() == y.keys(), 'Columns: '+f.name)
            for key in x:
                check(close(x[key], y[key]), f'{f.name}, row {i}, {key}')
    read = lambda p: json.loads((p/'coverage.json').read_text(encoding='utf-8'))
    check(read(source) == read(dest), 'Counts differ.')


def audit(out):
    source = {r['line']:r for r in records(ROOT/'observations.csv')}
    check(len(source)==398, 'n rows')
    eligibility=records(ROOT/'support.csv')
    check(len(eligibility)==len({(t['product'],t['sample']) for t in eligibility})==462, 'Product/sample grid')
    check(Counter(t['reason'] for t in eligibility)=={'observed':313,'unscored':60,'no_background':88,'missing_target':1}, 'Evidence counts')
    check({r['wb_line']for r in eligibility if r['status']=='hold'}==
          {k for k,r in source.items() if r['log_length']},'Outcome grid')
    for row in eligibility:
        if row['status']=='pending':
            check(not row['wb_line'] and row['background_table']=='9' and row['background_row'], 'Background-only row')
        if row['status']=='skip':
            check(not row['background_table'] and not row['background_row'], 'Ineligible row')
    predicted = records(out/'predictions.csv')
    scores = records(out/'metrics.csv')
    partitions=records(out/'partitions.csv')
    n_blocks=0
    for cohort in ('main','wide'):
        ids = {k for k,r in source.items() if r['log_length'] or cohort=='wide'}
        check(len(ids)==(313 if cohort=='main' else 398), 'Wrong row scope')
        for mode in ('pair','sample','group','double'):
            use=lambda t:t['cohort']==cohort and t['split']==mode
            observations=[r for r in predicted if use(r)]
            seen=Counter(p['line']for p in observations)
            check(set(seen)==ids and max(seen.values())==1,'Duplicates or gaps')
            blocks=defaultdict(set)
            for row in observations:
                line=row['line']
                truth=source[line]
                check(truth['y']==row['y'], 'Outcome mismatch')
                for k in ('history','target_history'):
                    check(bool(row[k])==(mode in ('pair','sample')),'Out-of-scope history')
                blocks[row['block']].add(line)
            for f in filter(use,partitions):
                n_blocks+=1
                held=blocks.pop(f['block'])
                check(set(f['test_lines'].split('|'))==held,'Block coverage')
                train=set()
                a=source[sorted(held)[0]]
                for line in ids:
                    r=source[line]
                    g=r['target']==a['target']
                    s=r['sample']==a['sample']
                    h=r['fold']==a['fold']
                    truth={'pair':g and s,'sample':s,'group':h,'double':h and s}[mode]
                    check(truth==(line in held),'Incorrect held-out unit')
                    if not truth and (mode!='double' or not (h or s)):
                        train.add(line)
                check(len(train)==int(f['n_train']) and len(held)==int(f['n_test']),'Counts')
                for k in ('product','target','rrid','sample'):
                    seen_ids={source[i][k] for i in train} - {''}
                    held_ids={source[i][k] for i in held} - {''}
                    both=k=='sample' and mode in ('pair','group') or k!='sample' and mode in ('pair','sample')
                    check(held_ids<=seen_ids if both else held_ids.isdisjoint(seen_ids), 'Overlapping identities')
            check(not blocks, 'A partition was omitted')
            for m in filter(use,scores):
                key=m['method']
                y=[int(x['y']) for x in observations]
                p=[float(x[key]) for x in observations]
                predicted_binary=[int(v>=.5) for v in p]
                cm=Counter(zip(y,predicted_binary))
                check([int(m[k]) for k in ('tn','fp','fn','tp')]==[cm[t]for t in ((0,0),(0,1),(1,0),(1,1))], 'Confusion matrix')
                check(close(mean((v-z)**2 for v,z in zip(p,y)),m['brier']),'Brier cross-check')
                check(close((cm[0,0]/y.count(0)+cm[1,1]/y.count(1))/2,m['balanced_accuracy']),'BA')
                check(cm[0,0]+cm[1,1]==int(m['correct']), 'Hit count')
                gaps=defaultdict(list)
                for v,z,x in zip(p,y,observations):
                    gaps[source[x['line']]['target']].append((float(x['reference'])-z)**2 - (v-z)**2)
                check(close(mean(mean(g)for g in gaps.values()),m['gain_target_equal']),'Cluster contrast')
    check(n_blocks==809 and len(predicted)==2844 and len(scores)==56, 'Incomplete validation')
    print(n_blocks,'partitions and',len(predicted),'held-out rows across all repeated designs checked.')
    ranked=records(out/'same_context.csv')
    for cohort in ('main','wide'):
        cells=[q for q in ranked if q['cohort']==cohort]
        unique=set()
        for pair in cells:
            a,b=source[pair['line_a']],source[pair['line_b']]
            check(a['target']==b['target'] and a['sample']==b['sample'] and a['product']!=b['product'], 'Mismatch')
            check(int(pair['diff'])==(a['y']!=b['y']),'Outcome contrast')
            check(int(pair['same_panel'])==(a['panel']==b['panel']),'Panel')
            unique.add((pair['line_a'], pair['line_b']))
        stats=(len(unique),sum(int(q['diff']) for q in cells),sum(int(q['diff'])*int(q['same_panel']) for q in cells))
        check(stats==((8,0,0) if cohort=='main' else (36,11,9)), 'Wrong pair counts')
    inventory=[r for r in records(out/'candidate_inventory.csv') if r['screen']=='needs_review']
    check(len(inventory)==36 and sum(int(r['reported_count'])for r in inventory)==333, 'Inventory')


def main():
    manifest=ROOT/'validation_checksums.sha256'
    if manifest.exists():
        for line in manifest.read_text(encoding='utf-8').splitlines():
            digest,path=line.split('  ',1)
            child=(ROOT/path).resolve()
            check(child.is_relative_to(ROOT) and child.is_file(),'Unexpected manifest path')
            check(hashlib.sha256(child.read_bytes()).hexdigest()==digest,'File changed: '+path)
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)
        bench.run(out)
        screen_candidates.run(out)
        compare_files(ROOT,out)
        audit(out)
    print('Recomputed results, eligibility and all numeric comparisons verified.')


if __name__=='__main__':
    main()
