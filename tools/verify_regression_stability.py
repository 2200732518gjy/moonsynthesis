"""Independent SVD/likelihood oracle and exact affine-recoding regressions.

Runtime code remains pure MoonBit. This development-only check uses SciPy's
bounded likelihood optimizer and LAPACK SVD, not the production QR/score solver.
Prediction references are evaluated in the original small design, never via a
large-origin covariance quadratic form. All recoded doubles are exactly equal
back in the original design, so quantization is not mistaken for instability.
"""
import argparse
import json
import math
import pathlib
import subprocess
import tempfile

import numpy as np
from scipy.linalg import svd
from scipy.optimize import minimize_scalar
from scipy.stats import norm, t

ROOT = pathlib.Path(__file__).resolve().parents[1]
FIELDS = {'model', 'count', 'residual_df', 'tau2', 'residual_q',
          'residual_heterogeneity_q', 'iterations', 'inference', 'alpha',
          'coefficients', 'covariance'}


def oracle(y, v, mods, points, mode, alpha):
    # Independent reference: direct restricted likelihood in a small design.
    X = np.column_stack([np.ones(len(y)), mods])
    Z = np.column_stack([np.ones(len(points)), points])
    unit = math.sqrt(float(min(v)))
    origin = float(y[0])
    ys, vs = (y - origin) / unit, v / unit**2
    def fit(tau):
        w = 1 / (vs + tau)
        u, singular, vt = svd(X * np.sqrt(w)[:, None], full_matrices=False)
        b = vt.T @ ((u.T @ (ys * np.sqrt(w))) / singular)
        q = float(np.dot(w, (ys - X @ b)**2))
        obj = float(np.log(vs + tau).sum() + 2*np.log(singular).sum() + q)
        return obj, b, singular, vt, q
    high = max(1., float(np.var(ys, ddof=1)) * 4)
    opt = minimize_scalar(lambda tau: fit(tau)[0], bounds=(0, high),
                          method='bounded', options={'xatol': 1e-12, 'maxiter': 2000})
    assert opt.success
    tau = 0. if fit(0)[0] <= opt.fun else float(opt.x)
    _, b, singular, vt, q = fit(tau)
    df = len(y) - X.shape[1]
    factor = max(1., q/df) if mode == 'modified-hk' else 1.
    # SVD factor directly gives positive variance, without normal equations.
    var = np.sum(((Z @ vt.T) / singular)**2, axis=1) * unit**2 * factor
    mean = origin + unit * (Z @ b)
    critical = t.isf(alpha/2, df) if mode == 'modified-hk' else norm.isf(alpha/2)
    pi = t.isf(alpha/2, df-1) * np.sqrt(tau*unit**2 + var)
    return dict(tau2=tau*unit**2, residual_q=q, estimate=mean,
                standard_error=np.sqrt(var), lower=mean-critical*np.sqrt(var),
                upper=mean+critical*np.sqrt(var), pi_lower=mean-pi, pi_upper=mean+pi)


def run(request, directory):
    path = directory/'request.json'
    path.write_text(json.dumps(request), encoding='utf-8')
    proc = subprocess.run(['node', str(ROOT/'tools/synthesis.mjs'), str(path)],
                          capture_output=True, text=True, encoding='utf-8', timeout=30)
    assert proc.returncode == 0, (proc.returncode, proc.stderr)
    response = json.loads(proc.stdout)
    assert response['ok'] is True, response
    assert response['version'] == 2
    fit = response['results']['regression']
    assert set(fit) == FIELDS, set(fit)
    assert all(math.isfinite(a) for row in fit['covariance'] for a in row)
    for j, row in enumerate(fit['covariance']):
        assert row[j] > 0
        for h, a in enumerate(row):
            assert abs(a-fit['covariance'][h][j]) <= 1e-12*max(1.,abs(a)), (j, h, a)
    return response['results']


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=pathlib.Path)
    args = parser.parse_args()
    rng = np.random.default_rng(20261205)
    maximum = 0.
    affine_maximum = 0.
    fits, predictions = 0, 0
    crossing = []
    def compare(a, b, tolerance):
        nonlocal maximum
        err = abs(a-b)/max(1., abs(b))
        maximum = max(maximum, err)
        assert math.isfinite(a) and err <= tolerance, (a, b, err, tolerance)
    with tempfile.TemporaryDirectory(prefix='synthesis-stability-') as tmp:
        directory = pathlib.Path(tmp)
        for case in range(16):
            m = [1, 2, 3, 8][case % 4]
            k = max(16, m+5)
            mods = rng.integers(-4, 5, (k, m)).astype(float)
            assert np.linalg.matrix_rank(np.column_stack([np.ones(k), mods])) == m+1
            points = np.vstack([np.zeros(m), mods[0], mods[1]/2, np.full(m, 12.)])
            amplitude = 2.**((case % 5)-2)
            v = amplitude**2 * (1 + rng.integers(0, 8, k))/8
            y = amplitude*(.4 + mods @ rng.integers(-2, 3, m)/4 + rng.normal(size=k)*(case % 4))
            if case == 0:
                # Closed-form zero-inclusion example, independent of any optimizer.
                mods = np.arange(k, dtype=float).reshape(k, 1)
                points = np.array([[7.5], [0.], [3.5], [20.]])
                y, v = np.ones(k), np.ones(k)
            for mode in ['normal', 'modified-hk']:
                reference = oracle(y, v, mods, points, mode, .05)
                baseline = None
                for transform in range(7):
                    units = np.ones(m)
                    offsets = np.zeros(m)
                    if transform:
                        offsets[:] = [2.e8, -2.e8, 2.**40, -2.**40,
                                      2.**40, -2.**40][transform-1]
                        if transform >= 5:
                            units = np.array([(-1.)**j * 2.**(8 if j % 2 else -8) for j in range(m)])
                            offsets *= np.array([(-1.)**j for j in range(m)])
                    recoded = mods*units + offsets
                    recoded_points = points*units + offsets
                    assert np.array_equal((recoded-offsets)/units, mods)
                    assert np.array_equal((recoded_points-offsets)/units, points)
                    order = np.arange(k)[::-1] if transform % 2 else np.arange(k)
                    req = dict(version=2, inference=mode, alpha=.05,
                               studies=[dict(id=f's{i}', effect=float(y[i]), variance=float(v[i])) for i in order],
                               names=[f'x{i}' for i in range(m)], moderators=recoded[order].tolist(),
                               predict=recoded_points.tolist())
                    result = run(req, directory)
                    compare(result['regression']['tau2'], reference['tau2'], 8e-6)
                    compare(result['regression']['residual_q'], reference['residual_q'], 8e-6)
                    for j, pred in enumerate(result['predictions']):
                        values = [pred['estimate'], pred['standard_error'], pred['confidence']['lower'],
                                  pred['confidence']['upper'], pred['prediction']['lower'], pred['prediction']['upper']]
                        for actual, key in zip(values, ['estimate', 'standard_error', 'lower', 'upper', 'pi_lower', 'pi_upper']):
                            compare(actual, float(reference[key][j]), 8e-6)
                        if baseline is not None:
                            for a, b in zip(values, baseline[j]):
                                error = abs(a-b)/max(1., abs(b))
                                affine_maximum = max(affine_maximum, error)
                                assert error < 2e-9, (case, mode, transform, a, b, error)
                        predictions += 1
                    if baseline is None:
                        baseline = [[p['estimate'], p['standard_error'], p['confidence']['lower'],
                                     p['confidence']['upper'], p['prediction']['lower'], p['prediction']['upper']]
                                    for p in result['predictions']]
                    fits += 1
        # A non-diagonal recoding makes two moderators highly correlated.
        # Oracle stays in independent x,z coordinates; this would detect dense
        # covariance cancellation even with small moderator origins.
        mods = np.array([[i-4, i*i % 7] for i in range(12)], dtype=float)
        y = 1 + .25*mods[:, 0] + .5*mods[:, 1]
        points = np.array([[0., 0.], [2., 3.], [1., -3.]])
        for mode in ['normal', 'modified-hk']:
            reference = oracle(y, np.ones(12), mods, points, mode, .05)
            for offset in [0., 2.**20, 2.**24, 2.**28]:
                recoded = np.column_stack([offset+mods[:, 0], offset+mods[:, 0]+mods[:, 1]/2.**20])
                target = np.column_stack([offset+points[:, 0], offset+points[:, 0]+points[:, 1]/2.**20])
                assert np.array_equal((recoded[:, 1]-recoded[:, 0])*2.**20, mods[:, 1])
                req = dict(version=2, inference=mode, studies=[dict(id=str(i), effect=float(a), variance=1.) for i,a in enumerate(y)],
                           names=['x', 'near-x'], moderators=recoded.tolist(), predict=target.tolist())
                result = run(req, directory)
                for j,pred in enumerate(result['predictions']):
                    for actual,key in [(pred['estimate'],'estimate'), (pred['standard_error'],'standard_error'),
                                       (pred['confidence']['lower'],'lower'), (pred['confidence']['upper'],'upper'),
                                       (pred['prediction']['lower'],'pi_lower'), (pred['prediction']['upper'],'pi_upper')]:
                        compare(actual, float(reference[key][j]), 3e-6)
                    predictions += 1
                if offset == 0:
                    coef = result['regression']['coefficients'][0]
                    compare(coef['standard_error'], float(reference['standard_error'][0]), 5e-8)
                    compare(coef['standard_error'], result['predictions'][0]['standard_error'], 1e-10)
                fits += 1
        # Minimal eight-study case: exact analytic mean variance = 1/8 and tau=0.
        for mode in ['normal', 'modified-hk']:
            for shift in [0., 2.e8, 1.e12, -1.e12]:
                q = dict(version=2, inference=mode, studies=[dict(id=str(i), effect=1., variance=1.) for i in range(8)],
                         names=['x'], moderators=[[shift+i] for i in range(8)], predict=[[shift+3.5]])
                result = run(q, directory)
                a = result['predictions'][0]
                compare(a['standard_error'], math.sqrt(1/8), 1e-12)
                compare(a['estimate'], 1., 1e-12)
                radius = t.isf(.025, 5)*math.sqrt(1/8)
                compare(a['prediction']['lower'], 1-radius, 3e-6)
                assert a['prediction']['lower'] > 0
                crossing.append(dict(inference=mode, offset=shift, prediction=a))
                fits += 1
                predictions += 1
    summary = dict(passed=True, seed=20261205, fits=fits, predictions=predictions,
                   independent_oracle='SciPy restricted-likelihood minimization + LAPACK SVD',
                   max_scaled_oracle_error=maximum, max_scaled_affine_error=affine_maximum,
                   zero_inclusion_regression=crossing)
    if args.output:
        args.output.write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
