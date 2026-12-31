"""复现事先固定的模型与留出评估。可选，需 NumPy。只读公开表，不写权重、不访问网络。"""
from pathlib import Path
from collections import defaultdict
import json
import numpy as np

HERE = Path(__file__).resolve().parent
NUM = {'log_length', 'log_mass', 'log_tpm', 'rel_tpm'}
ALLOWED = NUM | {'sample', 'location', 'host', 'clonality', 'ab_kind', 'kind'}
COLUMNS = ('ab', 'reference', 'joint', 'no_ab')


def read(file):
    return json.loads((HERE / (file + '.json')).read_text('utf-8'))


def check(ok, why):
    if not ok:
        raise ValueError(why)


def design(x, cols, train):
    """训练集决定标准化参数、缺失值和类别。训练集未出现的类别用全零指示向量。"""
    out = [np.ones(len(train))]
    for k in cols:
        check(k in ALLOWED, '输入列不在允许列表')
        if k in NUM:
            values = np.asarray(x[k], float)
            avg = np.nanmean(values[train])
            sd = np.nanstd(values[train]) or 1.
            out.append(np.clip((np.where(np.isnan(values), avg, values) - avg) / sd, -5, 5))
        else:
            values = np.asarray([v or 'undisclosed' for v in x[k]])
            out.extend((values == z).astype(float) for z in sorted(set(values[train])))
    return np.column_stack(out)


def link(z, count):
    z = np.clip(z, -40, 40)
    return np.exp(z) if count else 1 / (1 + np.exp(-z))


def solve(x, y, count):
    """原开发模型的 L2 惩罚。泊松按平均损失，逻辑按总损失，截距不受惩罚。"""
    coef = np.zeros(x.shape[1])
    mu = np.mean(y)
    if mu == 0 or (mu == 1 and not count):
        coef[0] = 40 if mu else -40
        return coef
    coef[0] = np.log(mu if count else mu / (1 - mu))
    penalty = np.full(len(coef), float(len(y) if count else 8))
    penalty[0] = 0.

    def objective(b):
        z = x @ b
        return np.sum((np.exp(z) if count else np.logaddexp(0, z)) - y*z) + .5*(penalty*b) @ b

    for _ in range(80):
        pred = link(x @ coef, count)
        grad = x.T @ (pred-y) + penalty*coef
        if max(abs(grad)) < 1.e-7:
            return coef
        weight = pred if count else pred*(1-pred)
        hess = x.T @ (x*weight[:, None]) + np.diag(penalty + 1.e-12)
        step = np.linalg.solve(hess, grad)
        t = 1.
        while objective(coef-t*step) > objective(coef) + 1.e-10:
            t /= 2
            check(t >= 1.e-12, '步长异常')
        coef -= t*step
    raise ArithmeticError('拟合未收敛')


def fit_test(x, cols, y, train, test, kind):
    design_x = design(x, cols, train)
    count = kind == 'count'
    labels = [(y > i).astype(float) for i in (0, 1)] if kind == 'ordinal' else [y]
    coefs = np.asarray([solve(design_x[train], label[train], count) for label in labels])
    p = link(design_x[test] @ coefs.T, count)
    if kind == 'ordinal':
        lo, hi = p.min(axis=1), p.max(axis=1)
        return np.column_stack((1-hi, hi-lo, lo))
    return p[:, 0]


def load(key):
    data, model = read('endpoints')[key], read('features')[key]
    rows = data['rows']
    check(len(model['rows']) == len(rows) and
          all(z[:2] == [r['product'], r['sample']] for r, z in zip(rows, model['rows'])), key+' 对齐')
    cols = model['columns']
    check(set(cols) <= ALLOWED and len(set(cols)) == len(cols), key+' 特征')
    x = {col: [r[j+2] for r in model['rows']] for j, col in enumerate(cols)}
    y = np.asarray([r['y'] for r in rows], float)
    return rows, x, y, model['models'], data['info']['kind']


def splits(rows, mode):
    """group 为原分组，double 额外排除样本类别，pair 只遮住靶点与样本的交叉格，sample 留出一个样本类别。"""
    f = np.asarray([r['fold'] for r in rows])
    g = np.asarray([r['target'] for r in rows])
    sample = np.asarray([r['sample'] for r in rows])
    ab = np.asarray([r['product'] for r in rows])
    if mode == 'group':
        for fold in sorted(set(f)):
            yield f != fold, f == fold
    elif mode == 'double':
        for fold, s in sorted(set(zip(f, sample))):
            yield (f != fold) & (sample != s), (f == fold) & (sample == s)
    elif mode == 'sample':
        for s in sorted(set(sample)):
            test = sample == s
            check(set(ab[test]) <= set(ab[~test]), '只留样本时每个产品必须在其他样本中出现')
            yield ~test, test
    elif mode == 'pair':
        for target, s in sorted(set(zip(g, sample))):
            test = (g == target) & (sample == s)
            check(set(ab[test]) <= set(ab[~test]) and s in sample[~test], '配对留出要求两侧单独见过')
            yield ~test, test
    else:
        raise KeyError(mode)


def evaluate(key, mode):
    rows, x, y, models, kind = load(key)
    shape = (len(rows), 3) if kind == 'ordinal' else (len(rows),)
    output = {name: np.full(shape, np.nan) for name in models}
    seen = np.zeros(len(rows), int)
    size = seen.copy()
    blocks = 0
    for train, test in splits(rows, mode):
        blocks += 1
        check(train.any() and test.any() and not (train & test).any(), '留出范围')
        for field in (['sample'] if mode == 'sample' else [] if mode == 'pair' else ['group','target','product','rrid'] + (['sample'] if mode == 'double' else [])):
            v = np.array([r[field] for r in rows])
            check(not ((set(v[train]) & set(v[test])) - {None, ''}), key+' 跨折 '+field)
        for name, cols in models.items():
            output[name][test] = fit_test(x, cols, y, train, test, kind)
        seen[test] += 1
        size[test] = train.sum()
    check((seen == 1).all() and all(np.isfinite(p).all() for p in output.values()), key+' 覆盖')
    return rows, output, size, blocks


def check_pairs():
    """方向比较时同一对的两条分值必须共用权重。"""
    rows, x, y, models, kind = load('D_record')
    lookup = {(r['product'], r['sample']): i for i, r in enumerate(rows)}
    f = np.array([r['fold'] for r in rows])
    s = np.array([r['sample'] for r in rows])
    groups = defaultdict(list)
    for p in read('paired'):
        groups[(p['fold'], *sorted((p['pos'], p['neg'])))].append(p)
    for (fold, a, b), pairs in groups.items():
        train = (f != fold) & (s != a) & (s != b)
        test = (f == fold) & ((s == a) | (s == b))
        for name in ('joint','reference','no_ab'):
            values = fit_test(x, models[name], y, train, test, kind)
            scores = dict(zip(np.flatnonzero(test), values))
            for p in pairs:
                u, v = (scores[lookup[p['ab'], t]] for t in (p['pos'], p['neg']))
                hit = 1 if u > v else .5 if u == v else 0
                check(p['n'] == train.sum() and p['compare'][name] == hit, '配对方向')


def main():
    records = {(r['product'],r['sample']):r for r in read('review')['rows'] if r['tag']=='hold'}
    for key in read('endpoints'):
        for mode in (('group','double','pair','sample') if key == 'D_record' else ('group',)):
            rows, output, size, blocks = evaluate(key, mode)
            for name, p in output.items():
                if mode == 'group':
                    expected = [r['pred'][name] for r in rows]
                else:
                    column = COLUMNS.index(name)
                    field = {'double':'two','pair':'pair','sample':'sampleOnly'}[mode]
                    expected = [records[r['product'],r['sample']][field][column] for r in rows]
                np.testing.assert_allclose(p, expected, rtol=1e-7, atol=1e-8, err_msg=key+' '+mode+' '+name)
            print('%-12s %-7s %d 轮，%d 条，复现通过' % (key,mode,blocks,len(rows)))
    check_pairs()
    print('203 对方向复算通过。未改变产品或训练资料。')


if __name__ == '__main__':
    main()
