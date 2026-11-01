"""Part B: Fraction reconstruction and independent mpmath SDP residuals.

Original PSD error is bounded using the already exact-verified congruence
lifts. This is numerical evidence; rational certification is a separate gate.
"""
from pathlib import Path
from fractions import Fraction as F
import json
import math
import sys
import time
import mpmath as mp

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/'verify'))
from verify_reduction import exact_model, affine


def evaluate(row, x):
    return row.get(-1,F(0)) + sum((v*x[j] for j,v in row.items() if j >= 0), F(0))


def audit(prepared, solution_path, tolerance, bound='lower', output_point=None, *, diagnostic=False):
    start = time.perf_counter()
    prepared = Path(prepared)
    s = json.loads(Path(solution_path).read_text())
    if s['status'] != 'Solved' and not diagnostic:
        return dict(passed=False, status=s['status'], reason='incomplete native solve')
    reduced = exact_model(prepared/'kernel.lxz')
    frames=[]
    frame=prepared
    while True:
        frames.append(frame)
        manifest=json.loads((frame/'manifest.json').read_text())
        if 'facial_parent' not in manifest:
            break
        frame=frame/manifest['facial_parent']
    original = exact_model(frames[-1]/'original.lxz')
    kernel = json.loads((prepared/'kernel-proof.json').read_text())
    x = list(map(lambda v:F(str(v)),s['x']))
    if len(x) != reduced['n']:
        raise ValueError('point dimensions differ')
    current=x
    equations_exact=True
    parent_lift_bound=F(1)
    for level,frame in enumerate(frames):
        coordinate=json.loads((frame/'coordinate-proof.json').read_text())
        permuted_x=[evaluate(affine(row),current) for row in coordinate['reconstruction']]
        permutation_path=frame/'permuted.lxz.permutation.json'
        order=(json.loads(permutation_path.read_text())['new_to_original']
               if permutation_path.exists() else list(range(len(permuted_x))))
        original_x=[F(0)]*len(permuted_x)
        for old,value in zip(order,permuted_x):
            original_x[old]=value
        frame_model=original if level==len(frames)-1 else exact_model(frame/'original.lxz')
        equations_exact &= all(evaluate(row,original_x)==0 for row in frame_model['rows'][frame_model['eq']:])
        if level:
            lifts=json.loads((frame/'kernel-proof.json').read_text())['blocks']
            parent_lift_bound*=max((sum((F(v)**2 for row in item['lift'] for v in row),F(0))
                                    for item in lifts),default=F(1))
        current=original_x
    objective_exact = evaluate(original['objective'],original_x) == evaluate(reduced['objective'],x)
    if output_point:
        Path(output_point).write_text(json.dumps(dict(x=[str(v) for v in original_x],
             representation='exact rational reconstruction of the native decimal point'),indent=2))
    mp.mp.dps = max(80,math.ceil(s['precision_bits']*math.log10(2))+30)
    num = lambda v:mp.mpf(v.numerator)/v.denominator
    mx = [num(v) for v in x]
    station = [num(reduced['objective'].get(j,F(0)))*(1 if bound=='lower' else -1)
               for j in range(len(x))]
    bnorm = mp.mpf(0)
    residual = mp.mpf(0)
    cone = mp.mpf(0)
    original_cone = mp.mpf(0)
    zvalues = list(map(lambda v:mp.mpf(str(v)),s['z']))
    svalues = list(map(lambda v:mp.mpf(str(v)),s['s']))
    objective = num(reduced['objective'].get(-1,F(0)))
    objective += mp.fsum(num(v)*mx[j] for j,v in reduced['objective'].items() if j>=0)
    sign = 1 if bound=='lower' else -1
    dual = sign*num(reduced['objective'].get(-1,F(0)))
    at = 0
    spectra = []
    lift_records = [record for record in kernel['blocks'] if record['indices']]
    for block, (side,offset) in enumerate(reduced['blocks']):
        h, z, slack = mp.matrix(side),mp.matrix(side),mp.matrix(side)
        for j in range(side):
            for i in range(j+1):
                factor = 1 if i==j else mp.sqrt(2)
                z[i,j] = z[j,i] = zvalues[at]/factor
                slack[i,j] = slack[j,i] = svalues[at]/factor
                at += 1
        for i in range(side):
            for j in range(side):
                row = reduced['rows'][offset+i*side+j]
                h[i,j] = num(row.get(-1,F(0))) + mp.fsum(num(v)*mx[k] for k,v in row.items() if k>=0)
                y = -z[i,j]
                dual += num(row.get(-1,F(0)))*y
                for k,v in row.items():
                    if k>=0:
                        station[k] += num(v)*y
                if i<=j:
                    factor=1 if i==j else mp.sqrt(2)
                    bnorm=max(bnorm,abs(factor*num(row.get(-1,F(0)))))
                    residual=max(residual,abs(factor*(h[i,j]-slack[i,j])))
        hp = mp.eigsy(h,eigvals_only=True)[0]
        zp = mp.eigsy(z,eigvals_only=True)[0]
        sp = mp.eigsy(slack,eigvals_only=True)[0]
        lift_bound = sum((F(v)**2 for row in lift_records[block]['lift'] for v in row),F(0))
        original_cone=max(original_cone,max(0,-hp)*num(lift_bound*parent_lift_bound))
        cone=max(cone,max(0,-hp)/(1+max(map(abs,h))),
                 max(0,-zp)/(1+max(map(abs,z))),max(0,-sp)/(1+max(map(abs,slack))))
        spectra.append(dict(side=side,primal_min=str(hp),dual_min=str(zp),
                            original_congruence_norm_bound=str(lift_bound)))
    cmax=max((abs(num(v)) for j,v in reduced['objective'].items() if j>=0),default=mp.mpf(0))
    obmax=max((abs(num(row.get(-1,F(0)))) for row in original['rows']),default=mp.mpf(0))
    metrics=dict(primal_linear=residual/(1+bnorm),dual_linear=max(map(abs,station),default=mp.mpf(0))/(1+cmax),
                 relative_gap=abs(sign*objective-dual)/(1+abs(objective)+abs(dual)),
                 cone_violation=cone,original_psd_violation_bound=original_cone/(1+obmax))
    passed=equations_exact and objective_exact and all(v<=mp.mpf(tolerance) for v in metrics.values())
    result = dict(passed=bool(passed),tolerance=tolerance,evidence='numerical mpmath spectra plus exact rational reconstruction',
                original_equalities_exact=equations_exact,original_objective_exact=objective_exact,
                exact_reconstruction_frames=len(frames),parent_congruence_norm_bound=str(parent_lift_bound),
                audit_decimal_digits=mp.mp.dps,objective_original=str(objective),
                dual_objective_original=str(sign*dual),spectra=spectra,
                metrics={k:str(v) for k,v in metrics.items()},seconds=time.perf_counter()-start)
    if diagnostic:
        # Inspect an incomplete iterate without changing its native status or
        # allowing it through the production acceptance gate.
        result.update(passed=False,point_metrics_passed=bool(passed),native_status=s['status'],
                      diagnostic_only=True)
    return result
