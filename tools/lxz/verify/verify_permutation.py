"""Independent streaming verification of every exact variable relabeling."""
from pathlib import Path
from fractions import Fraction as F
import hashlib
import json
from itertools import zip_longest


def verify(original, permuted, record):
    proof = json.loads(Path(record).read_text())
    order = proof['new_to_original']
    with Path(original).open() as a, Path(permuted).open() as b:
        if a.readline() != b.readline():
            raise ValueError('model formats differ')
        ah, bh = a.readline().split(), b.readline().split()
        if ah != bh:
            raise ValueError('dimensions differ')
        n, _, count, _, nnz = map(int, ah)
        if sorted(order) != list(range(n)):
            raise ValueError('permutation is not a bijection')
        for _ in range(count):
            if a.readline() != b.readline():
                raise ValueError('PSD block was changed')
        if F(a.readline()) != F(b.readline()):
            raise ValueError('objective constant was changed')
        ca, cb = [list(map(F, f.readline().split())) for f in (a, b)]
        if len(ca) != n or len(cb) != n or cb != [ca[j] for j in order]:
            raise ValueError('objective coefficients differ')
        if list(map(F,a.readline().split())) != list(map(F,b.readline().split())):
            raise ValueError('affine constants differ')
        count_entries = 0
        for la, lb in zip_longest(a,b):
            if la is None or lb is None:
                raise ValueError('entry counts differ')
            i, j, v = la.split()
            u, k, w = lb.split()
            if int(i) != int(u) or int(j) != order[int(k)] or F(v) != F(w):
                raise ValueError('constraint coefficient differs')
            count_entries += 1
        if count_entries != nnz:
            raise ValueError('truncated permutation')
    for key, path in [('source_sha256',original),('permuted_sha256',permuted)]:
        if hashlib.sha256(Path(path).read_bytes()).hexdigest() != proof[key]:
            raise ValueError('permutation input hash differs')
    return dict(status='exact_verified', variables=n, coefficients_checked=nnz,
                objective='exactly_preserved', arithmetic='Python fractions.Fraction')
