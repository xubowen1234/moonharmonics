"""Independent SVD and 800-digit decimal checks for weighted fitting regressions.
Synthetic inputs are emitted via the public API, not copied reference coefficients.
"""
import argparse
import decimal
import json
import math
import pathlib
import subprocess

import numpy as np
from scipy.linalg import lstsq
from scipy.special import sph_harm_y


def real_basis(degree, angles):
    theta, phi = np.asarray(angles).T
    result = []
    for l in range(degree + 1):
        for m in range(-l, l + 1):
            y = sph_harm_y(l, abs(m), theta, phi)
            result.append(y.real if m == 0 else math.sqrt(2) * (y.real if m > 0 else y.imag))
    return np.asarray(result).T


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--target', default='wasm-gc')
    parser.add_argument('--output', type=pathlib.Path)
    args = parser.parse_args()
    root = pathlib.Path(__file__).resolve().parents[1]
    run = subprocess.run(['moon', 'run', 'tools/fit_reference', '--target', args.target], cwd=root,
                         text=True, capture_output=True, encoding='utf-8')
    if run.returncode:
        raise RuntimeError(run.stderr)
    records = [json.loads(line) for line in run.stdout.splitlines() if line.startswith('{')]
    if len(records) != 40:
        raise AssertionError(f'fit reference output count: expected 40, got {len(records)}')
    comparisons = 0
    max_coefficient_error = 0.0
    max_rms_error = 0.0
    for record in records:
        degree = int(record['degree'])
        w = np.asarray(record['weights'])
        y = np.asarray(record['values'])
        # Independent mathematical contract: zero rows contribute exactly nothing.
        active = w > 0
        w, y = w[active], y[active]
        actual = np.asarray(record['coefficients'])
        if degree == 0:
            # Binary64-weight ratios may be as small as 1e-616; decimal avoids
            # reproducing either the old or new implementation's scaling path.
            with decimal.localcontext() as ctx:
                ctx.prec = 800
                D = lambda x: decimal.Decimal.from_float(float(x))
                weights, values = list(map(D, w)), list(map(D, y))
                total = sum(weights)
                mean = sum(a * b for a, b in zip(weights, values)) / total
                rms = (sum(a * (b - mean)**2 for a, b in zip(weights, values)) / total).sqrt()
                expected = np.asarray([float(mean * D(math.sqrt(4 * math.pi)))])
                expected_rms = float(rms)
            rank = 1
        else:
            b = real_basis(degree, np.asarray(record['angles'])[active])
            # SVD uses SciPy/LAPACK gelsd, rather than MoonBit Householder QR.
            # Scale data and roots independently, only for the well-scaled fields.
            sy = np.max(np.abs(y))
            rootw = np.sqrt(w) / np.max(np.sqrt(w))
            solution, _, rank, _ = lstsq(b * rootw[:, None], (y / sy) * rootw,
                                         cond=1e-12, lapack_driver='gelsd')
            expected = solution * sy
            residual = (b @ solution - y / sy) * rootw
            expected_rms = float(np.linalg.norm(residual) / np.linalg.norm(rootw) * sy)
        expected_rank = (degree + 1)**2
        if rank != expected_rank or record['rank'] != expected_rank:
            raise AssertionError(f"degree {degree}: expected rank {expected_rank}, "
                                 f"reference {rank}, got {record['rank']}")
        if actual.shape != expected.shape:
            raise AssertionError(f'degree {degree}: expected coefficient shape {expected.shape}, got {actual.shape}')
        if not np.all(np.isfinite(actual)) or not math.isfinite(record['rms']):
            raise AssertionError(f'degree {degree}: non-finite coefficients or RMS')
        scale = max(float(np.max(np.abs(expected))), 1e-308)
        coefficient_error = float(np.max(np.abs(actual / scale - expected / scale)))
        rms_scale = max(abs(expected_rms), 1e-308)
        rms_error = abs(record['rms'] / rms_scale - expected_rms / rms_scale)
        if not coefficient_error <= 2e-12:
            raise AssertionError(f'degree {degree}: scaled coefficient error {coefficient_error}, tolerance 2e-12')
        if not rms_error <= 2e-11:
            raise AssertionError(f"degree {degree}: relative RMS error {rms_error}, tolerance 2e-11, "
                                 f"expected {expected_rms}, got {record['rms']}")
        max_coefficient_error = max(max_coefficient_error, coefficient_error)
        max_rms_error = max(max_rms_error, rms_error)
        comparisons += actual.size + 2
    result = dict(target=args.target, records=len(records), scalar_comparisons=comparisons,
                  oracle='SciPy 1.16.3 LAPACK gelsd SVD and Python decimal 800-digit exact binary64-input statistics',
                  max_scaled_coefficient_error=max_coefficient_error, max_relative_rms_error=max_rms_error,
                  passed=True)
    text = json.dumps(result, indent=2)
    if args.output:
        args.output.write_text(text + '\n', encoding='utf-8')
    print(text)


if __name__ == '__main__':
    main()
