"""Diagnostic exact column permutation to keep frequently used moments free."""
from pathlib import Path
from fractions import Fraction
import argparse
import hashlib
import json


def permute(source, output):
    with Path(source).open() as f:
        magic, header = f.readline(), f.readline()
        n, rows, count, eq, nnz = map(int, header.split())
        blocks = [f.readline() for _ in range(count)]
        constant, objective, rhs = f.readline(), f.readline().split(), f.readline()
        psd, equations = [0]*n, [0]*n
        for line in f:
            i, j, _ = line.split()
            (psd if int(i) < eq else equations)[int(j)] += 1
    order = sorted(range(n), key=lambda j: (-int(Fraction(objective[j]) != 0),
                                           -psd[j], equations[j], j))
    inverse = [0]*n
    for new, old in enumerate(order):
        inverse[old] = new
    with Path(source).open() as f, Path(output).open('w') as out:
        for _ in range(2+count+3):
            f.readline()
        out.write(magic+header+''.join(blocks)+constant)
        out.write(' '.join(objective[j] for j in order)+'\n'+rhs)
        for line in f:
            i, j, v = line.split()
            out.write(f'{i} {inverse[int(j)]} {v}\n')
    Path(str(output)+'.permutation.json').write_text(json.dumps(dict(
        source=str(Path(source).resolve()),
        source_sha256=hashlib.sha256(Path(source).read_bytes()).hexdigest(),
        permuted_sha256=hashlib.sha256(Path(output).read_bytes()).hexdigest(),
        new_to_original=order),indent=2))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('source',type=Path)
    ap.add_argument('output',type=Path)
    a=ap.parse_args()
    permute(a.source,a.output)
