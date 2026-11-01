#!/usr/bin/env python3
"""Exact LXZ preparation, native SDPX solve, and independent acceptance.

No archived iterate, reference objective, pickle, or input script is executed.
Prepared models are explicit, hash-checked, precision-independent artifacts.
"""
from pathlib import Path
from decimal import Decimal, localcontext
import argparse
import hashlib
import json
import math
import os
import shutil
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'verify'))
from convert import convert
from permute import permute
from export_candidate import export
from verify_permutation import verify as verify_permutation
from verify_reduction import verify as verify_coordinate
from verify_kernel import verify as verify_kernel
from audit import audit


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for part in iter(lambda:f.read(1<<20),b''):
            h.update(part)
    return h.hexdigest()


def write(path,value):
    Path(path).write_text(json.dumps(value,indent=2)+'\n')


def execute(args,out,label,timeout,env=None):
    start=time.perf_counter()
    with (out/(label+'.stdout')).open('w') as stdout, (out/(label+'.stderr')).open('w') as stderr:
        p=subprocess.Popen(list(map(str,args)),stdout=stdout,stderr=stderr,env=env,start_new_session=True)
        write(out/(label+'.process.json'),dict(pid=p.pid,command=list(map(str,args))))
        killed=False
        while True:
            child,status,usage=os.wait4(p.pid,os.WNOHANG)
            if child:
                p.returncode=os.waitstatus_to_exitcode(status)
                break
            if not killed and time.perf_counter()-start>timeout:
                os.killpg(p.pid,signal.SIGKILL)
                killed=True
            time.sleep(.05)
    record=dict(command=list(map(str,args)),exit_code=p.returncode,watchdog=killed,
                process_seconds=time.perf_counter()-start,
                peak_rss_bytes=usage.ru_maxrss*(1 if sys.platform=='darwin' else 1024))
    write(out/(label+'.run.json'),record)
    if p.returncode:
        raise RuntimeError(f'{label}: exit {p.returncode}; see {out/(label+".stderr")}')
    return record


def prepare(model,out,order='frequency',seconds=300):
    out=out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    start=time.perf_counter()
    original=out/'original.lxz'
    shutil.copyfile(model,original)
    source=original
    files=['original.lxz']
    if order=='frequency':
        source=out/'permuted.lxz'
        permute(original,source)
        record=out/'permuted.lxz.permutation.json'
        write(out/'permutation-verified.json',verify_permutation(original,source,record))
        files+=['permuted.lxz','permuted.lxz.permutation.json','permutation-verified.json']
    helper=ROOT/'build/lxz-prepare'
    execute([helper,'coordinate',source,out/'coordinate.lxz',out/'coordinate-proof.json'],out,'coordinate',seconds)
    write(out/'coordinate-verified.json',verify_coordinate(source,out/'coordinate.lxz',out/'coordinate-proof.json'))
    execute([helper,'kernel',out/'coordinate.lxz',out/'kernel.lxz',out/'kernel-proof.json'],out,'kernel',seconds)
    write(out/'kernel-verified.json',verify_kernel(out/'coordinate.lxz',out/'kernel.lxz',out/'kernel-proof.json'))
    files+=['coordinate.lxz','coordinate-proof.json','coordinate-verified.json',
            'kernel.lxz','kernel-proof.json','kernel-verified.json']
    manifest=dict(format='SDPX_LXZ_PREPARED_1',source=str(Path(model).resolve()),order=order,
                  source_sha256=sha(model),helper_sha256=sha(helper),
                  artifacts={f:sha(out/f) for f in files},
                  setup_and_independent_verification_seconds=time.perf_counter()-start)
    write(out/'manifest.json',manifest)
    return manifest


def checked_prepared(path):
    manifest=json.loads((path/'manifest.json').read_text())
    if manifest['format']!='SDPX_LXZ_PREPARED_1':
        raise ValueError('unsupported prepared format')
    for name,digest in manifest['artifacts'].items():
        if sha(path/name)!=digest:
            raise ValueError(f'prepared artifact changed: {name}; prepare it again')
    for name in ['coordinate-verified.json','kernel-verified.json']:
        if json.loads((path/name).read_text())['status']!='exact_verified':
            raise ValueError('prepared model lacks an exact equivalence check')
    if 'facial_parent' in manifest:
        parent=checked_prepared(path/manifest['facial_parent'])
        exposing=json.loads((path/'exposure-verified.json').read_text())
        if (exposing['status']!='exact_verified' or manifest['source_sha256']!=parent['source_sha256']
            or exposing['original_sha256']!=sha(path/manifest['facial_parent']/'kernel.lxz')
            or exposing['augmented_sha256']!=sha(path/'original.lxz')):
            raise ValueError('facial reconstruction chain differs from its exact proof')
    return manifest


def precision(bits,tolerance):
    if bits!='auto':
        value=int(bits)
        if value not in [53,128,256,512,768,1024]:
            raise ValueError('unsupported native precision')
        return value
    # Reserve roughly two bits of arithmetic for each target accuracy bit,
    # plus 128 guard bits, for the ill-conditioned NT scaling of these data.
    # This is an explicit starting policy, not a universal condition bound.
    with localcontext() as context:
        context.prec=80
        target=Decimal(tolerance)
        if not target.is_finite() or not 0<target<1:
            raise ValueError('tolerance must lie strictly between zero and one')
        needed=math.ceil(-2*target.ln()/Decimal(2).ln()+128)
    for value in [128,256,512,768,1024]:
        if value>=needed:
            return value
    raise ValueError('target exceeds the compiled precision budget; choose an explicit supported width')


def solve(prepared,binary,out,bits='auto',tolerance=None,bound='lower',seconds=900,
          threads=1,certificate=True,full_original=False):
    prepared,binary,out=prepared.resolve(),binary.resolve(),out.resolve()
    manifest=checked_prepared(prepared)
    tolerance=tolerance or ('1e-7' if bits=='53' else '1e-100')
    selected=precision(bits,tolerance)
    out.mkdir(parents=True,exist_ok=False)
    input_path=out/'input.json'
    convert(prepared/'kernel.lxz',input_path,selected,bound,seconds,tolerance)
    identity=dict(precision_bits=selected,requested_bits=bits,tolerance=tolerance,
                  source_sha256=manifest['source_sha256'],binary_sha256=sha(binary),
                  input_sha256=sha(input_path),bound=bound,threads=threads,
                  prepared_manifest_sha256=sha(prepared/'manifest.json'))
    write(out/'identity.json',identity)
    print(json.dumps(identity),flush=True)
    env=dict(os.environ,VECLIB_MAXIMUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
             SDPX_RECEIPT=str(out/'receipt.json'))
    start=time.perf_counter()
    # Incomplete results are retained, audited as failures, and never promoted.
    try:
        native=execute([binary,input_path,'--precision',str(selected),'--threads',str(threads),
                        '--output',out/'solution.json'],out,'native',seconds+60,env)
    except RuntimeError:
        if not (out/'solution.json').exists():
            raise
        native=json.loads((out/'native.run.json').read_text())
    check=audit(prepared,out/'solution.json',tolerance,bound,out/'original-point.json')
    write(out/'numerical-audit.json',check)
    result=dict(**identity,native=native,numerical_audit_passed=check['passed'],
                accepted=False,status='numerical_audit_failed')
    if check['passed']:
        result.update(accepted=True,status='numerically_verified')
        if certificate and selected>53:
            export(prepared/'kernel.lxz',out/'solution.json',out/'candidate.json')
            try:
                execute([ROOT/'build/lxz-certify',prepared/'kernel.lxz',out/'candidate.json',
                         out/'exact-candidate.json',out/'exact-bounds.json',bound,tolerance],out,'certify',seconds)
                command=[sys.executable,ROOT/'verify/verify_exact_bounds.py',prepared/'kernel.lxz',
                         out/'exact-candidate.json',out/'exact-bounds.json','--output',out/'exact-verified.json']
                if full_original:
                    source=(prepared/'permuted.lxz' if (prepared/'permuted.lxz').exists() else prepared/'original.lxz')
                    command+=['--original',source,'--reconstruction',prepared/'coordinate-proof.json']
                execute(command,out,'verify-exact',seconds)
                exact=json.loads((out/'exact-verified.json').read_text())
                result.update(accepted=bool(exact['target_met']),status=(
                    'exact_verified' if exact['target_met'] else 'exact_interval_too_wide'))
            except RuntimeError as error:
                result.update(accepted=False,status='certificate_failed',error=str(error))
    result['solve_and_acceptance_seconds']=time.perf_counter()-start
    write(out/'result.json',result)
    return result


def workflow(model,out,binary,bits='auto',tolerance=None,bound='lower',seconds=900,threads=4):
    from facial import facial
    out=out.resolve();out.mkdir(parents=True,exist_ok=False)
    prepare(model,out/'basic',seconds=seconds)
    faces=facial(out/'basic',out/'facial',binary,bits=256,seconds=seconds,threads=threads)
    # An unresolved interior search does not discard a valid SDP. The main
    # solve still uses all exact-verified constraints and the original gate.
    result=solve(Path(faces['final_prepared']),binary,out/'solve',bits,tolerance,bound,seconds,threads)
    write(out/'workflow.json',dict(facial_status=faces['status'],final_prepared=faces['final_prepared'],result=result))
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest='command',required=True)
    p=sub.add_parser('import')
    p.add_argument('directory',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--lambda',dest='coupling',required=True);p.add_argument('--h',default='0.05')
    p=sub.add_parser('prepare')
    p.add_argument('model',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--order',choices=['original','frequency'],default='frequency')
    p.add_argument('--seconds',type=float,default=300)
    p=sub.add_parser('solve')
    p.add_argument('prepared',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--binary',type=Path,required=True)
    p.add_argument('--bits',default='auto');p.add_argument('--tolerance')
    p.add_argument('--bound',choices=['lower','upper'],default='lower')
    p.add_argument('--seconds',type=float,default=900);p.add_argument('--threads',type=int,default=1)
    p.add_argument('--no-certificate',action='store_true');p.add_argument('--full-original-audit',action='store_true')
    p=sub.add_parser('run',help='prepare, reduce verified PSD faces, solve, and independently verify')
    p.add_argument('model',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--binary',type=Path,required=True);p.add_argument('--bits',default='auto')
    p.add_argument('--tolerance');p.add_argument('--bound',choices=['lower','upper'],default='lower')
    p.add_argument('--seconds',type=float,default=900);p.add_argument('--threads',type=int,default=4)
    a=ap.parse_args()
    if a.command=='import':
        if a.output.exists():
            raise ValueError('output already exists')
        a.output.parent.mkdir(parents=True,exist_ok=True)
        result=execute([ROOT/'build/lxz-prepare','import',a.directory,a.coupling,a.h,a.output],
                       a.output.parent,a.output.name+'.import',300)
    elif a.command=='prepare':
        result=prepare(a.model,a.output,a.order,a.seconds)
    elif a.command=='run':
        result=workflow(a.model,a.output,a.binary,a.bits,a.tolerance,a.bound,a.seconds,a.threads)
    else:
        result=solve(a.prepared,a.binary,a.output,a.bits,a.tolerance,a.bound,a.seconds,
                     a.threads,not a.no_certificate,a.full_original_audit)
    print(json.dumps(result,indent=2))
    return 0 if result.get('accepted',True) else 2


if __name__=='__main__':
    sys.exit(main())
