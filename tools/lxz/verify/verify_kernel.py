"""逐个仿射系数精确验证 F=A H A^T，以及主子矩阵选择 A[I,:]=I。"""
from pathlib import Path
from verify_reduction import require
from fractions import Fraction as F
import argparse
import json
import time
from verify_reduction import exact_model, add

def verify(original_path, reduced_path, certificate_path):
    start = time.monotonic()
    original, reduced = (exact_model(original_path), exact_model(reduced_path))
    proof = json.loads(Path(certificate_path).read_text())
    require(proof['format'] == 'LXZ_COMMON_KERNEL_1', 'exact verification failed')
    require(original['n'] == reduced['n'] and original['objective'] == reduced['objective'], 'exact verification failed')
    require(len(proof['blocks']) == len(original['blocks']), 'exact verification failed')
    at = block_index = 0
    checked = 0
    for (size, offset), record in zip(original['blocks'], proof['blocks']):
        indices = record['indices']
        r = len(indices)
        require(indices == sorted(set(indices)) and all((0 <= i < size for i in indices)), 'exact verification failed')
        A = [[F(x) for x in row] for row in record['lift']]
        require(len(A) == size and all((len(row) == r for row in A)), 'exact verification failed')
        for a, i in enumerate(indices):
            require(A[i] == [F(int(a == b)) for b in range(r)], 'exact verification failed')
        H = [[original['rows'][offset + i * size + j] for j in indices] for i in indices]
        if r:
            require(reduced['blocks'][block_index] == (r, at), 'exact verification failed')
            block_index += 1
        for i in range(r):
            for j in range(r):
                require(H[i][j] == reduced['rows'][at], 'exact verification failed')
                at += 1
        AH = [[{} for _ in range(r)] for _ in range(size)]
        for i in range(size):
            for a in range(r):
                if A[i][a]:
                    for b in range(r):
                        add(AH[i][b], H[a][b], A[i][a])
        for i in range(size):
            for j in range(size):
                reconstructed = {}
                for b in range(r):
                    if A[j][b]:
                        add(reconstructed, AH[i][b], A[j][b])
                require(reconstructed == original['rows'][offset + i * size + j], f'identity failed at {offset},{i},{j}')
                checked += 1
    require(at == reduced['eq'] and block_index == len(reduced['blocks']), 'exact verification failed')
    require(original['rows'][original['eq']:] == reduced['rows'][reduced['eq']:], 'exact verification failed')
    return dict(status='exact_verified', arithmetic='Python fractions.Fraction', variables=original['n'], original_block_sizes=[n for n, _ in original['blocks']], reduced_block_sizes=[n for n, _ in reduced['blocks']], affine_matrix_identities_checked=checked, objective='exactly_preserved', seconds=time.monotonic() - start, conclusion='PSD equivalence proved by exact coefficient identities and full-column-rank lifts')
if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('original', type=Path)
    ap.add_argument('reduced', type=Path)
    ap.add_argument('certificate', type=Path)
    ap.add_argument('--output', type=Path)
    a = ap.parse_args()
    result = verify(a.original, a.reduced, a.certificate)
    text = json.dumps(result, indent=2)
    if a.output:
        a.output.write_text(text)
    print(text)
