"""AbRely v1.0.1 | unchanged design and likelihood functions extracted from replay.py.
https://github.com/drzy-chan/AbRely/blob/v1.0.1/replay.py
"""
import numpy as np

NUM = {'log_length', 'log_mass', 'log_tpm', 'rel_tpm'}
ALLOWED = NUM | {'sample', 'location', 'host', 'clonality', 'ab_kind', 'kind'}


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


