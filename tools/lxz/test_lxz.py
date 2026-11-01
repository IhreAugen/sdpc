"""Small independent acceptance tests; writes all artifacts to a fresh folder."""
from pathlib import Path
from fractions import Fraction as F
import argparse
import json
import shutil
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'verify'))
from lxz import prepare,solve,checked_prepared,write,execute
from verify_kernel import verify as verify_kernel
from verify_exposure import verify as verify_exposure
from facial import attach_parent
from lifted_directions import directions
from audit import audit


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--binary',type=Path,required=True)
    ap.add_argument('--work-dir',type=Path,required=True)
    a=ap.parse_args()
    out=a.work_dir.resolve();out.mkdir(parents=True,exist_ok=False)
    model=out/'shifted-sqrt2.lxz'
    model.write_text('LXZSDP 1\n1 4 1 4 2\n2 0\n3\n1\n2 0 0 1\n1 0 1\n2 0 1\n')
    prepared=out/'prepared'
    prepare(model,prepared)
    tests=[]
    for bits,bound,tol in [('53','lower','1e-7'),('256','lower','1e-30'),('512','upper','1e-100')]:
        run=out/f'solve-{bits}-{bound}'
        r=solve(prepared,a.binary,run,bits,tol,bound,60)
        if not r['accepted']:
            raise AssertionError(r)
        if bits!='53':
            bounds=json.loads((run/'exact-bounds.json').read_text())
            lo,hi=F(bounds['lower_exact']),F(bounds['upper_exact'])
            # Part C only: compare the computed interval with 3 +/- sqrt(2)
            # using rational squares, without any floating reference value.
            if bound=='lower':
                valid=lo<hi<3 and (3-lo)**2>=2 and (3-hi)**2<=2
            else:
                valid=3<lo<hi and (lo-3)**2<=2 and (hi-3)**2>=2
            if not valid or hi-lo>=F(tol):
                raise AssertionError('independent exact analytic comparison failed')
        else:
            import mpmath as mp
            check=json.loads((run/'numerical-audit.json').read_text())
            if abs(mp.mpf(check['objective_original'])-(3-mp.sqrt(2)))>=mp.mpf(tol):
                raise AssertionError('shifted objective differs')
            # A good point with an incomplete native status is diagnostic
            # evidence only; neither audit entry point may promote it.
            incomplete=json.loads((run/'solution.json').read_text())
            incomplete['status']='AlmostSolved'
            incomplete_path=out/'synthetic-incomplete.json'
            write(incomplete_path,incomplete)
            ordinary=audit(prepared,incomplete_path,tol)
            diagnostic=audit(prepared,incomplete_path,tol,diagnostic=True)
            if (ordinary['passed'] or diagnostic['passed']
                    or not diagnostic['point_metrics_passed']
                    or diagnostic['native_status']!='AlmostSolved'):
                raise AssertionError('diagnostic audit promoted an incomplete solve')
            tests.append(dict(name='diagnostic_does_not_promote_native_failure',passed=True))
        tests.append(dict(name=f'shifted_sqrt2_{bits}_{bound}',passed=True))
    # A proposal can miss a coefficient direction; the complete identity
    # check must discover it, rather than accepting the proposed rank.
    pencil=out/'missing-direction.lxz'
    pencil.write_text('LXZSDP 1\n3 4 1 4 4\n2 0\n0\n1 0 0\n0 0 0 0\n0 0 1\n1 1 1\n2 1 1\n3 2 1\n')
    execute([ROOT/'build/lxz-prepare','kernel',pencil,out/'pencil-reduced.lxz',out/'pencil-proof.json'],out,'pencil',60)
    verify_kernel(pencil,out/'pencil-reduced.lxz',out/'pencil-proof.json')
    tests.append(dict(name='complete_affine_identity_recovers_missing_direction',passed=True))
    corrupt=json.loads((out/'pencil-proof.json').read_text())
    corrupt['blocks'][0]['lift'][0][0]='2'
    write(out/'corrupt-proof.json',corrupt)
    try:
        verify_kernel(pencil,out/'pencil-reduced.lxz',out/'corrupt-proof.json')
    except (AssertionError,ValueError):
        tests.append(dict(name='corrupt_lift_rejected',passed=True))
    else:
        raise AssertionError('corrupt lift accepted')
    altered=out/'altered-prepared';shutil.copytree(prepared,altered)
    with (altered/'kernel.lxz').open('a') as f:
        f.write('\n')
    try:
        checked_prepared(altered)
    except ValueError:
        tests.append(dict(name='modified_prepared_model_rejected',passed=True))
    else:
        raise AssertionError('changed model accepted with stale verification')
    # Two PSD blocks expose a non-coordinate face. The surviving third
    # block is the shifted sqrt(2) problem, giving an exact analytic check
    # of the complete multi-stage reconstruction and unchanged objective.
    face_model=out/'face-example.lxz'
    face_model.write_text('LXZSDP 1\n3 12 3 12 9\n2 0\n2 4\n2 8\n3\n0 0 1\n'
                          '0 0 0 1 1 1 1 1 2 0 0 1\n'
                          '0 0 1\n1 1 1\n2 1 1\n4 0 -1\n4 1 2\n5 1 1\n6 1 1\n9 2 1\n10 2 1\n')
    face_base=out/'face-base';prepare(face_model,face_base)
    directions(face_base,out/'lifted-directions.txt')
    execute([ROOT/'build/lxz-prepare','search',face_base/'kernel.lxz',out/'lifted-directions.txt',out/'found-exposure.txt'],out,'search-exposure',60)
    execute([ROOT/'build/lxz-prepare','expose',face_base/'kernel.lxz',out/'found-exposure.txt',out/'searched-augmented.lxz'],out,'search-expose',60)
    verify_exposure(face_base/'kernel.lxz',out/'searched-augmented.lxz',out/'found-exposure.txt')
    tests.append(dict(name='lifted_direction_search_returns_exact_certificate',passed=True))
    exposure=out/'exposure.txt'
    exposure.write_text('LXZEXPOSE 1\n2\n0 1/2 1 0\n1 1/2 1 -1\n')
    augmented=out/'face-augmented.lxz'
    execute([ROOT/'build/lxz-prepare','expose',face_base/'kernel.lxz',exposure,augmented],out,'expose',60)
    verify_exposure(face_base/'kernel.lxz',augmented,exposure)
    child=out/'face-child';prepare(augmented,child,'original')
    attach_parent(child,face_base,exposure)
    r=solve(child,a.binary,out/'solve-face','256','1e-30','lower',60)
    if not r['accepted']:
        raise AssertionError('exact face solve failed')
    original=json.loads((out/'solve-face/original-point.json').read_text())
    if list(map(F,original['x'][:2]))!=[0,0]:
        raise AssertionError('original constrained variables were not reconstructed exactly')
    bounds=json.loads((out/'solve-face/exact-bounds.json').read_text())
    lo,hi=F(bounds['lower_exact']),F(bounds['upper_exact'])
    if not (lo<hi<3 and (3-lo)**2>=2 and (3-hi)**2<=2 and hi-lo<F('1e-30')):
        raise AssertionError('face transformation changed the original optimum')
    tests.append(dict(name='noncoordinate_face_and_nested_original_reconstruction',passed=True))
    invalid=out/'invalid-exposure.txt'
    invalid.write_text('LXZEXPOSE 1\n2\n0 1/2 1 0\n1 1/2 1 -2\n')
    try:
        execute([ROOT/'build/lxz-prepare','expose',face_base/'kernel.lxz',invalid,out/'invalid-model.lxz'],out,'invalid-exposure',60)
    except RuntimeError:
        tests.append(dict(name='false_affine_exposure_rejected',passed=True))
    else:
        raise AssertionError('invalid face was accepted')
    altered_child=out/'altered-child';shutil.copytree(child,altered_child)
    with (altered_child/'parent/kernel.lxz').open('a') as f:
        f.write('\n')
    try:
        checked_prepared(altered_child)
    except ValueError:
        tests.append(dict(name='changed_facial_parent_cache_rejected',passed=True))
    else:
        raise AssertionError('changed facial parent was accepted')
    write(out/'tests.json',dict(passed=len(tests),tests=tests))
    print(json.dumps(tests,indent=2))


if __name__=='__main__':
    main()
