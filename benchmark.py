"""AbRely | retrospective, four-way evaluation of a published binary recording task.

Usage: python -B benchmark.py [NEW_RESULT_DIR]. Reads local data only.
The study has already been inspected. These are explorations, not a new test set.
"""
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations
import csv
import hashlib
import json
import sys
import numpy as np
from core import check, design, solve, link

ROOT = Path(__file__).resolve().parent
DATA = ROOT
SEED = 20261227
MODES = ('pair', 'sample', 'group', 'double')
VARIABLES = {
    'ab': ['log_length', 'log_mass', 'location'],
    'reference': ['log_tpm', 'rel_tpm'],
    'joint': ['log_length', 'log_mass', 'location', 'sample', 'log_tpm', 'rel_tpm'],
    'no_ab': ['log_mass', 'location', 'sample', 'log_tpm', 'rel_tpm'],
    'no_rna': ['log_mass', 'location', 'log_length', 'sample'],
}
ARMS = ('main', 'wide')


def read_csv(name):
    with (DATA / name).open('r', encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def save_csv(path, rows):
    with path.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def load():
    raw = read_csv('observations.csv')
    for r in raw:
        for key in ('line', 'fold', 'y'):
            r[key] = int(r[key])
        for key in ('log_length', 'log_mass', 'rel_tpm', 'log_tpm'):
            r[key] = float(r[key]) if r[key] != '' else None
        check(r['y'] in (0, 1), 'Unobserved outcomes cannot be scored.')
    check(len(raw) == len({r['line'] for r in raw}) ==
          len({(r['product'], r['sample']) for r in raw}) == 398, 'Check duplicates')
    for col in ('target', 'product', 'rrid'):
        assigned = {}
        for r in raw:
            if r[col]:
                check(assigned.setdefault(r[col], r['fold']) == r['fold'], 'Inconsistent group')
    archive = {int(r['line']): r for r in read_csv('released_scores.csv')}
    check(set(archive) == {r['line'] for r in raw if r['log_length'] is not None}, 'Incorrect cohort')
    check(len(archive) == 313, 'Check cohort size')
    return raw, archive


def blocks(rows, mode):
    """Split identifiers only. No outcome, score or image is used to form folds."""
    target, sample, fold = (np.array([r[k] for r in rows]) for k in ('target', 'sample', 'fold'))
    if mode == 'pair':
        for g, s in sorted(set(zip(target, sample))):
            test = (target == g) & (sample == s)
            yield str(g)+'/'+str(s), ~test, test
    elif mode == 'sample':
        for s in sorted(set(sample)):
            yield str(s), sample != s, sample == s
    elif mode == 'group':
        for f in sorted(set(fold)):
            yield str(f), fold != f, fold == f
    elif mode == 'double':
        for f, s in sorted(set(zip(fold, sample))):
            yield str(f)+'/'+str(s), (fold != f) & (sample != s), (fold == f) & (sample == s)
    else:
        raise ValueError(mode)


def check_split(arrays, mode, tr, te):
    check(tr.any() and te.any() and not (tr & te).any(), 'Invalid partition')
    for key, values in arrays.items():
        train_ids, test_ids = set(values[tr]) - {''}, set(values[te]) - {''}
        if key == 'sample':
            known = mode in ('pair', 'group')
        elif key == 'cell':
            known = False
        else:
            known = mode in ('pair', 'sample')
        if known:
            check(test_ids <= train_ids, 'Expected prior exposure: '+key)
        else:
            check(test_ids.isdisjoint(train_ids), 'Unexpected prior exposure: '+key)


def offset_model(features, training_labels, identities, tr, te):
    """Separate benchmark, limited to the settings where the product was observed.
    Same training-fold expression terms plus L2-shrunk product or target intercepts.
    No outcome from a withheld pair or sample is available at fit time.
    """
    x = design(features, VARIABLES['reference'], tr)
    offsets = np.column_stack([identities == a for a in sorted(set(identities[tr]))])
    check(np.all(offsets[te].sum(axis=1) == 1), 'History requires prior observations')
    x = np.column_stack([x, offsets])
    return link(x[te] @ solve(x[tr], training_labels, False), False)


def inputs(rows):
    """Only explicit feature and indexing columns cross into validation."""
    x = {k: [r[k] for r in rows] for k in VARIABLES['joint']}
    ids = {k: np.array([r[k] for r in rows]) for k in ('target', 'product', 'rrid', 'sample')}
    ids['cell'] = np.array([r['target']+'|'+r['sample'] for r in rows])
    return x, ids


def method_names(mode):
    check(mode in MODES, 'Unknown evaluation design')
    names = [*VARIABLES, 'prior']
    if mode in ('pair', 'sample'):
        names.extend(['history', 'target_history'])
    return names


def fit_block(x, ids, mode, tr, te, training_labels):
    """Test answers, omitted answers and archived scores are excluded by construction."""
    check_split(ids, mode, tr, te)
    check(training_labels.shape==(int(tr.sum()),), 'Provide training labels only')
    check(set(training_labels)=={0., 1.}, 'Single-class or invalid training data')
    out = {}
    for name, columns in VARIABLES.items():
        basis = design(x, columns, tr)
        coef = solve(basis[tr], training_labels, False)
        out[name] = link(basis[te] @ coef, False)
    out['prior'] = np.full(te.sum(), training_labels.mean())
    if mode in ('pair', 'sample'):
        out['history'] = offset_model(x, training_labels, ids['product'], tr, te)
        out['target_history'] = offset_model(x, training_labels, ids['target'], tr, te)
    check(set(out)==set(method_names(mode)), 'Unexpected model for this design')
    return out


def predict(rows, mode, arm, archive):
    y = np.array([r['y'] for r in rows], dtype=float)
    x, ids = inputs(rows)
    names = method_names(mode)
    preds = {k: np.full(len(rows), np.nan) for k in names}
    which = np.empty(len(rows), dtype=object)
    seen = np.zeros(len(rows), int)
    split_rows = []
    for fold, tr, te in blocks(rows, mode):
        seen[te] += 1
        which[te] = fold
        split_rows.append(dict(cohort=arm, split=mode, block=fold, n_train=int(tr.sum()),
                               n_test=int(te.sum()), omitted=int((~tr & ~te).sum()),
                               test_lines='|'.join(str(rows[j]['line']) for j in np.flatnonzero(te))))
        for name, values in fit_block(x, ids, mode, tr, te, y[tr]).items():
            preds[name][te] = values
    check((seen == 1).all(), 'Every row must be held out exactly once per mode')
    for name, p in preds.items():
        check(np.all((p >= 0) & (p <= 1)), 'Invalid probability')
        if arm == 'main' and mode != 'sample' and name in ('ab', 'reference', 'joint', 'no_ab'):
            gold = np.array([float(archive[r['line']][mode+'_'+name]) for r in rows])
            np.testing.assert_allclose(p, gold, rtol=1e-7, atol=1e-8, err_msg=mode+' '+name)
    return y, preds, which.tolist(), split_rows


def classification(y, p):
    decision = (p >= .5)
    tn = int(((y == 0) & ~decision).sum())
    tp = int(((y == 1) & decision).sum())
    fp = int(((y == 0) & decision).sum())
    fn = int(((y == 1) & ~decision).sum())
    n = len(y)
    tnr = tn/(tn+fp) if tn+fp else None
    tpr = tp/(tp+fn) if tp+fn else None
    ba = (tnr+tpr)/2 if tnr is not None and tpr is not None else None
    return dict(n=n, correct=tn+tp, accuracy=(tn+tp)/n, balanced_accuracy=ba,
                zero_recall=tnr, nonzero_recall=tpr, tn=tn, fp=fp, fn=fn, tp=tp,
                brier=float(np.mean((p-y)**2)))


def compare(y, p, base, genes, samples):
    # Positive values mean smaller loss for p. Weight targets equally as in v1.0.1.
    d = (base-y)**2 - (p-y)**2
    groups = [np.mean(d[genes == g]) for g in sorted(set(genes))]
    rng = np.random.default_rng(SEED)
    interval = np.quantile(rng.choice(groups, size=(5000, len(groups))).mean(axis=1), [.025,.975])
    # Influence diagnostic on fixed held-out scores, not additional refits.
    deleted = []
    for s in sorted(set(samples)):
        means = [np.mean(d[(genes == g) & (samples != s)]) for g in sorted(set(genes[samples != s]))]
        deleted.append(np.mean(means))
    changed = (p >= .5) != (base >= .5)
    wins = int((changed & ((p >= .5) == y)).sum())
    return dict(gain_target_equal=float(np.mean(groups)), ci_low=float(interval[0]),
                ci_high=float(interval[1]), omit_one_sample_low=float(min(deleted)),
                omit_one_sample_high=float(max(deleted)), wins=wins, losses=int(changed.sum())-wins)


def same_context(rows, arm):
    grouped = defaultdict(list)
    for r in rows:
        grouped[r['target'], r['sample']].append(r)
    pairs = []
    for (g, s), items in sorted(grouped.items()):
        for a, b in combinations(sorted(items, key=lambda r: r['line']), 2):
            check(a['product'] != b['product'], 'Duplicate product')
            pairs.append(dict(cohort=arm, target=g, sample=s, panel_a=a['panel'], panel_b=b['panel'],
                              same_panel=int(a['panel']==b['panel']), line_a=a['line'], line_b=b['line'],
                              y_a=a['y'], y_b=b['y'], diff=int(a['y'] != b['y']),
                              missing_length_a=int(a['log_length'] is None),
                              missing_length_b=int(b['log_length'] is None)))
    return pairs


def describe(rows, pairs):
    different = [r for r in pairs if r['diff']]
    strict = [r for r in pairs if r['same_panel']]
    count = lambda arr, key: len({r[key] for r in arr})
    return dict(n=len(rows), positive=sum(r['y'] for r in rows), antibody_ids=count(rows,'product'),
                targets=count(rows,'target'), samples=count(rows,'sample'),
                cells=len({(r['target'],r['sample']) for r in rows}),
                paired_targets=count(pairs, 'target'), pairs=len(pairs),
                different=len(different), different_targets=count(different,'target'),
                same_panel_pairs=len(strict), same_panel_different=sum(r['diff'] for r in strict),
                same_panel_different_targets=count([r for r in strict if r['diff']], 'target'),
                panel=dict(Counter(r['panel'] for r in rows)))


def run(destination):
    destination.mkdir(exist_ok=True, parents=True)
    raw, archive = load()
    excluded = [r for r in raw if r['log_length'] is None]
    summary = {'reference':'expression only', 'post_hoc':True, 'seed':SEED,
               'extra':describe(excluded, same_context(excluded, 'extra'))}
    metrics, predictions, folds, pairs, by_sample, reliability, subgroups = [], [], [], [], [], [], []
    contrasts = []
    for arm in ARMS:
        rows = [r for r in raw if arm == 'wide' or r['log_length'] is not None]
        pair_list = same_context(rows, arm)
        pairs.extend(pair_list)
        summary[arm] = describe(rows, pair_list)
        genes = np.array([r['target'] for r in rows])
        samples = np.array([r['sample'] for r in rows])
        missing = np.array([r['log_length'] is None for r in rows])
        for mode in MODES:
            y, preds, which, blocks_used = predict(rows, mode, arm, archive)
            folds.extend(blocks_used)
            for j, r in enumerate(rows):
                predictions.append(dict(cohort=arm, split=mode, block=which[j], line=r['line'], y=r['y'],
                                        **{k:float(p[j]) for k,p in preds.items()}))
            for method, p in preds.items():
                unit = dict(cohort=arm, split=mode, method=method)
                m = dict(**unit, blocks=len(blocks_used), **classification(y, p),
                         **compare(y, p, preds['reference'], genes, samples))
                metrics.append(m)
                if method in ('joint','reference','history','target_history'):
                    for s in sorted(set(samples)):
                        use = samples==s
                        by_sample.append(dict(**unit, sample=s, **classification(y[use], p[use])))
                    # Equal-width bins chosen for description; no thresholds were tuned.
                    for j in range(5):
                        sub = np.minimum(np.floor(5*p).astype(int), 4) == j
                        n = int(sub.sum())
                        reliability.append(dict(**unit, lower=j/5, upper=(j+1)/5, n=n,
                                                mean_score=float(p[sub].mean()) if n else None,
                                                frac_nonzero=float(y[sub].mean()) if n else None))
                if arm == 'wide':
                    for nm, sel in [('complete', ~missing), ('missing_length',missing)]:
                        subgroups.append(dict(**unit, stratum=nm, **classification(y[sel],p[sel])))
            if 'history' in preds:
                contrasts.append(dict(cohort=arm, split=mode,
                                      **compare(y, preds['history'], preds['target_history'], genes, samples)))
            yhat = preds['joint']
            print(arm, mode, len(blocks_used), 'blocks', 'correct', int(((yhat>=.5)==y).sum()),
                  'Brier', round(float(np.mean((yhat-y)**2)),6))
    for name, items in [('history_control', contrasts), ('metrics',metrics),('predictions',predictions),('partitions',folds),
                        ('same_context',pairs),('by_sample',by_sample),
                        ('reliability_bins',reliability),('wide_strata',subgroups)]:
        save_csv(destination/(name+'.csv'), items)
    (destination/'coverage.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print('All archived values reproduced (313 rows x 3 splits x 4 methods).')
    print('Every withheld row checked once per cohort and split. No updated deployment model.')


if __name__=='__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'rerun')
