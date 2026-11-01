"""Part A: exact LXZ rational model -> SDPX upper-triangle svec JSON.

No results or reference objectives are read. Rationals are rounded only at
the final decimal serialization, with 40 guard digits beyond working bits.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, localcontext
import argparse
import hashlib
import json
import math
import sys
import time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'verify'))
from verify_reduction import exact_model


def convert(model_path, output, bits=53, bound='lower', seconds=60,
            tolerance=None, kkt='auto'):
    start = time.perf_counter()
    model = exact_model(model_path)
    n = model['n']
    tol = tolerance or ('1e-7' if bits == 53 else '1e-30')
    digits = math.ceil(bits * math.log10(2)) + 40
    with localcontext() as ctx:
        ctx.prec = digits
        sqrt2 = Decimal(2).sqrt()

        def decimal(value, factor=Decimal(1)):
            return Decimal(value.numerator) / Decimal(value.denominator) * factor

        def wire(value):
            return float(value) if bits == 53 else str(value)

        columns, rhs, cones = [[] for _ in range(n)], [], []

        def append(row, psd, factor=Decimal(1)):
            at = len(rhs)
            # A*x+s=b: PSD s=F0+F*x; equality E*x=-e.
            rhs.append(wire(decimal(row.get(-1, F(0)), factor) * (1 if psd else -1)))
            for j, value in row.items():
                if j >= 0:
                    columns[j].append((at, wire(decimal(value, factor) * (-1 if psd else 1))))

        neq = len(model['rows']) - model['eq']
        if neq:
            cones.append({'ZeroConeT': neq})
            for row in model['rows'][model['eq']:]:
                append(row, False)
        for side, offset in model['blocks']:
            cones.append({'PSDTriangleConeT': side})
            for j in range(side):
                for i in range(j + 1):
                    row = model['rows'][offset + i * side + j]
                    if row != model['rows'][offset + j * side + i]:
                        raise ValueError('LXZ matrix is not exactly symmetric')
                    append(row, True, Decimal(1) if i == j else sqrt2)
        sign = 1 if bound == 'lower' else -1
        q = [wire(decimal(model['objective'].get(j, F(0))) * sign) for j in range(n)]
        ptr, indices, values = [0], [], []
        for column in columns:
            indices.extend(i for i, _ in column)
            values.extend(v for _, v in column)
            ptr.append(len(indices))
        scalar = lambda s: float(s) if bits == 53 else s
        settings = dict(verbose=True, max_iter=250, time_limit=seconds,
                        kkt_form=kkt, max_threads=1, tol_original=scalar(tol))
        if bits > 53:
            # In the fixed-tau phase, full feasibility correction combined
            # with a 0.1 centering floor separates residual decay from mu.
            # This leaves a margin for independent rational certification.
            settings['centering_floor'] = '0.1'
        for name in ['tol_gap_abs', 'tol_gap_rel', 'tol_feas', 'tol_infeas_abs',
                     'tol_infeas_rel', 'tol_ktratio']:
            settings[name] = scalar(str(Decimal(tol) / 100))
        problem = dict(P=dict(m=n, n=n, colptr=[0]*(n+1), rowval=[], nzval=[]),
                       A=dict(m=len(rhs), n=n, colptr=ptr, rowval=indices, nzval=values),
                       b=rhs, q=q, cones=cones, settings=settings)
        output = Path(output)
        output.write_text(json.dumps(problem, separators=(',', ':')) + '\n')
        receipt = dict(model=str(Path(model_path).resolve()),
                       model_sha256=hashlib.sha256(Path(model_path).read_bytes()).hexdigest(),
                       input_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
                       bits=bits, tolerance=tol, bound=bound, n=n, m=len(rhs),
                       nnz=len(values), decimal_digits=digits,
                       objective_constant=str(model['objective'].get(-1, F(0))),
                       seconds=time.perf_counter()-start)
        output.with_suffix('.conversion.json').write_text(json.dumps(receipt, indent=2))
        return receipt


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('model', type=Path)
    ap.add_argument('output', type=Path)
    ap.add_argument('--bits', type=int, default=53)
    ap.add_argument('--bound', choices=['lower', 'upper'], default='lower')
    ap.add_argument('--seconds', type=float, default=60)
    ap.add_argument('--tolerance')
    ap.add_argument('--kkt', default='auto')
    a = ap.parse_args()
    print(json.dumps(convert(a.model, a.output, a.bits, a.bound, a.seconds, a.tolerance, a.kkt)))
