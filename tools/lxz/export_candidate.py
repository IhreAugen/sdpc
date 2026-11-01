"""Decode SDPX's dual svec into LXZ's full symmetric negative dual.

This is a candidate, not a certificate. The independent rational certifier
must correct stationarity and prove both positive definiteness conditions.
"""
from pathlib import Path
from decimal import Decimal, localcontext
import argparse
import json
import math


def export(model, solution, output):
    with Path(model).open() as f:
        if f.readline().strip() != 'LXZSDP 1':
            raise ValueError('invalid LXZ model')
        n, rows, count, eq, _ = map(int, f.readline().split())
        blocks = [tuple(map(int, f.readline().split())) for _ in range(count)]
    if rows != eq:
        raise ValueError('exact certification requires eliminated equalities')
    s = json.loads(Path(solution).read_text())
    if s['status'] != 'Solved':
        raise ValueError('incomplete solver result is not accepted')
    if len(s['x']) != n or len(s['z']) != sum(d*(d+1)//2 for d, _ in blocks):
        raise ValueError('candidate dimensions differ')
    with localcontext() as ctx:
        ctx.prec = math.ceil(s['precision_bits']*math.log10(2))+40
        root2 = Decimal(2).sqrt()
        at, dual = 0, []
        for side, _ in blocks:
            matrix = [[Decimal(0)]*side for _ in range(side)]
            for j in range(side):
                for i in range(j+1):
                    value = -Decimal(str(s['z'][at]))/(1 if i == j else root2)
                    matrix[i][j] = matrix[j][i] = value
                    at += 1
            dual.extend(str(v) for row in matrix for v in row)
        Path(output).write_text(json.dumps(dict(x=[str(v) for v in s['x']], y=dual), indent=2))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    for k in ['model', 'solution', 'output']:
        ap.add_argument(k, type=Path)
    a = ap.parse_args()
    export(a.model, a.solution, a.output)
