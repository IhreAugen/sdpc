"""独立 Fraction / Schur 补验证原问题可行性、约化对偶可行性和严格包围区间。"""
from pathlib import Path
from verify_reduction import require
from fractions import Fraction as F
import argparse
import hashlib
import json
import time
from verify_reduction import exact_model, affine, substitute

def psd_rank(matrix):
    """与 C++ 整数 Bareiss 不同，使用有理数带置换 Schur 补；允许精确零核。"""
    a = [row[:] for row in matrix]
    n = len(a)
    rank = 0
    require(all((a[i][j] == a[j][i] for i in range(n) for j in range(i))), 'exact verification failed')
    for k in range(n):
        if any((a[i][i] < 0 for i in range(k, n))):
            raise AssertionError('negative exact PSD diagonal')
        pivot = next((i for i in range(k, n) if a[i][i] > 0), None)
        if pivot is None:
            require(all((a[i][j] == 0 for i in range(k, n) for j in range(k, n))), 'nonzero offdiagonal with zero diagonal')
            break
        if pivot != k:
            a[k], a[pivot] = (a[pivot], a[k])
            for row in a:
                row[k], row[pivot] = (row[pivot], row[k])
        diagonal = a[k][k]
        rank += 1
        for i in range(k + 1, n):
            if not a[i][k]:
                continue
            coefficient = a[i][k] / diagonal
            for j in range(i, n):
                a[i][j] = a[j][i] = a[i][j] - coefficient * a[j][k]
    return rank

def evaluate(row, x):
    return row.get(-1, F(0)) + sum((value * x[j] for j, value in row.items() if j >= 0))

def verify(model_path, candidate_path, bounds_path, original_path=None, reconstruction_path=None):
    start = time.monotonic()
    m = exact_model(model_path)
    candidate = json.loads(Path(candidate_path).read_text())
    bounds = json.loads(Path(bounds_path).read_text())
    x = [F(v) for v in candidate['x']]
    y = [F(v) for v in candidate['y']]
    require(len(x) == m['n'] and len(y) == m['eq'], 'exact verification failed')
    sign = 1 if bounds['bound'] == 'lower' else -1
    station = {j: sign * v for j, v in m['objective'].items() if j >= 0}
    for row, multiplier in zip(m['rows'], y):
        for j, value in row.items():
            if j >= 0:
                station[j] = station.get(j, F(0)) + value * multiplier
    require(all((v == 0 for v in station.values())), 'exact dual stationarity failed')
    ranks = []
    for block, (n, offset) in enumerate(m['blocks']):
        primal = [[evaluate(m['rows'][offset + i * n + j], x) for j in range(n)] for i in range(n)]
        dual = [[-y[offset + i * n + j] for j in range(n)] for i in range(n)]
        rp, rd = (psd_rank(primal), psd_rank(dual))
        require(rp == n and rd == n, 'candidate is not strictly positive definite')
        ranks.append((rp, rd))
        print(f'exact reduced primal/dual block {block} size {n} passed', flush=True)
    primal = sign * evaluate(m['objective'], x)
    dual = sign * m['objective'].get(-1, F(0)) + sum((row.get(-1, F(0)) * v for row, v in zip(m['rows'], y)))
    lo, hi = (dual, primal) if sign == 1 else (-primal, -dual)
    width = hi - lo
    require(lo == F(bounds['lower_exact']) and hi == F(bounds['upper_exact']) and (width == F(bounds['width_exact'])), 'exact verification failed')
    require(width >= 0, 'exact verification failed')
    require(F(bounds['lower_outward_decimal']) <= lo and F(bounds['upper_outward_decimal']) >= hi, 'decimal interval is not outward rounded')
    require((width < F(bounds['tolerance'])) == bounds['target_met'], 'exact verification failed')
    if bounds['target_met']:
        require(F(bounds['upper_outward_decimal']) - F(bounds['lower_outward_decimal']) < F(bounds['tolerance']), 'printed interval exceeds target width')
    original_ranks = []
    if original_path is not None:
        original = exact_model(original_path)
        proof = json.loads(Path(reconstruction_path).read_text())
        mapping = [affine(row) for row in proof['reconstruction']]
        reconstructed = [evaluate(row, x) for row in mapping]
        require(evaluate(original['objective'], reconstructed) == evaluate(m['objective'], x), 'original objective differs')
        require(all((evaluate(row, reconstructed) == 0 for row in original['rows'][original['eq']:])), 'original equality failed')
        for block, (n, offset) in enumerate(original['blocks']):
            matrix = [[evaluate(original['rows'][offset + i * n + j], reconstructed) for j in range(n)] for i in range(n)]
            original_ranks.append(psd_rank(matrix))
            print(f'exact original primal block {block} size {n} rank {original_ranks[-1]} passed', flush=True)
    return dict(status='independently_exact_verified', arithmetic='Python fractions.Fraction', method='permuted rational Schur complements, full exact stationarity and original reconstruction', target_met=bounds['target_met'], tolerance=bounds['tolerance'], lower_outward_decimal=bounds['lower_outward_decimal'], upper_outward_decimal=bounds['upper_outward_decimal'], original_equalities_exactly_zero=original_path is not None, original_psd_ranks=original_ranks, reduced_primal_dual_ranks=ranks, seconds=time.monotonic() - start, bounds_sha256=hashlib.sha256(Path(bounds_path).read_bytes()).hexdigest(), candidate_sha256=hashlib.sha256(Path(candidate_path).read_bytes()).hexdigest())
if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('model', type=Path)
    ap.add_argument('candidate', type=Path)
    ap.add_argument('bounds', type=Path)
    ap.add_argument('--original', type=Path)
    ap.add_argument('--reconstruction', type=Path)
    ap.add_argument('--output', type=Path, required=True)
    a = ap.parse_args()
    result = verify(a.model, a.candidate, a.bounds, a.original, a.reconstruction)
    a.output.write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))
