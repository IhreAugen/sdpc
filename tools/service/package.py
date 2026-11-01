"""Build new Mac host/client archives from an already verified solver binary."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import zipfile


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--binary', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    a = p.parse_args()
    if platform.system() != 'Darwin' or platform.machine() != 'arm64':
        raise RuntimeError('This packager targets the tested Apple Silicon Mac host')
    a.out.mkdir(parents=True, exist_ok=False)
    repo = Path(__file__).resolve().parents[2]
    host = a.out / 'sdpc-server-macos-arm64'
    source = host / 'repository'
    names = subprocess.check_output(['git','-C',str(repo),'ls-files','-z']).split(b'\0')
    names += subprocess.check_output(['git','-C',str(repo),'ls-files','--others','--exclude-standard','-z']).split(b'\0')
    for name in sorted(set(n.decode() for n in names if n)):
        target = source / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(repo / name, target)
    (host/'runtime').mkdir()
    shutil.copy2(a.binary, host/'runtime/sdpx')
    helper = source/'tools/lxz/build'
    helper.mkdir()
    prefix = Path(os.environ.get('GMP_PREFIX','/opt/homebrew/opt/gmp')).resolve()
    commands = []
    for name, executable in [('prepare_main.cpp','lxz-prepare'),('certify_main.cpp','lxz-certify')]:
        command = ['c++','-O3','-std=c++20','-I'+str(prefix/'include'),
                   str(source/'tools/lxz/src'/name),'-o',str(helper/executable),
                   str(prefix/'lib/libgmpxx.a'),str(prefix/'lib/libgmp.a')]
        subprocess.run(command, check=True)
        commands.append(command)
    import mpmath
    (host/'vendor').mkdir()
    shutil.copytree(Path(mpmath.__file__).parent,host/'vendor/mpmath',
                    ignore=shutil.ignore_patterns('__pycache__','*.pyc','tests'))
    (host/'licenses').mkdir()
    dist = importlib.metadata.distribution('mpmath')
    license_path = next(x for x in dist.files if str(x).endswith('/LICENSE'))
    shutil.copy2(dist.locate_file(license_path),host/'licenses/mpmath-LICENSE')
    for name in ['COPYING','COPYING.LESSERv3','AUTHORS']:
        shutil.copy2(prefix/name,host/'licenses'/('GMP-'+name))
    (host/'licenses/COMPONENTS.txt').write_text(
        'GMP 6.3.0 / MPFR 4.2.2: LGPLv3+; https://gmplib.org/ and https://www.mpfr.org/\n'
        'Solver source, Cargo.lock, build instructions and retained upstream notices: repository/\n'
        'GMP/MPFR sources are supplied by pinned gmp-mpfr-sys 1.6.8: https://crates.io/crates/gmp-mpfr-sys/1.6.8\n'
        'mpmath 1.3.0: BSD; included with its license in vendor/ and licenses/.\n')
    for name, bind in [('启动本机服务.command','127.0.0.1'),('启动局域网服务.command','0.0.0.0')]:
        path = host/name
        path.write_text('#!/bin/sh\nset -eu\ncd "$(dirname "$0")"\n'
                        'mkdir -p state\nexport PYTHONPATH="$PWD/vendor${PYTHONPATH:+:$PYTHONPATH}"\n'
                        'exec python3 repository/tools/service/server.py --binary "$PWD/runtime/sdpx" '
                        '--jobs "$PWD/state/jobs" --token-file "$PWD/state/token.txt" --host '+bind+'\n')
        path.chmod(0o755)
    shutil.copy2(repo/'tools/service/README.md',host/'README.md')
    client = a.out/'sdpc-client'
    client.mkdir()
    shutil.copy2(repo/'tools/service/client.py',client/'client.py')
    shutil.copy2(repo/'tools/service/README.md',client/'README.md')
    (client/'example.lxz').write_text('LXZSDP 1\n1 4 1 4 2\n2 0\n3\n1\n2 0 0 1\n1 0 1\n2 0 1\n')
    model = dict(P=dict(m=1,n=1,colptr=[0,0],rowval=[],nzval=[]),q=[1],
                 A=dict(m=3,n=1,colptr=[0,1],rowval=[1],nzval=[-2**.5]),b=[1,0,2],
                 cones=[dict(PSDTriangleConeT=2)],settings=dict(verbose=False))
    (client/'example.json').write_text(json.dumps(model,indent=2))
    # Binary linkage must have no dependency on this Mac's Homebrew paths.
    linkage = {}
    for binary in [host/'runtime/sdpx',*helper.iterdir()]:
        value = subprocess.check_output(['otool','-L',str(binary)],text=True)
        if '/opt/homebrew' in value or '/Users/' in value.split('\n',1)[1]:
            raise RuntimeError('Unbundled host library: '+value)
        linkage[str(binary.relative_to(host))] = value
    metadata = dict(platform=platform.platform(),tested_host_os=platform.mac_ver()[0],
                    solver_sha256=hashlib.sha256(a.binary.read_bytes()).hexdigest(),
                    helper_build_commands=commands,linkage=linkage,python_required='3.11+',
                    precision_bits=[53,128,256,512,768,1024],source_base=subprocess.check_output(
                        ['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip())
    (host/'BUILD.json').write_text(json.dumps(metadata,indent=2))
    manifest = {str(f.relative_to(host)):hashlib.sha256(f.read_bytes()).hexdigest()
                for f in sorted(host.rglob('*')) if f.is_file()}
    (host/'SHA256SUMS').write_text(''.join(h+'  '+name+'\n' for name,h in manifest.items()))
    outputs=[]
    for folder in [host,client]:
        archive = a.out/(folder.name+'.zip')
        with zipfile.ZipFile(archive,'x',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for path in sorted(folder.rglob('*')):
                if path.is_file():
                    z.write(path,path.relative_to(a.out))
        digest=hashlib.sha256(archive.read_bytes()).hexdigest()
        archive.with_suffix('.zip.sha256').write_text(digest+'  '+archive.name+'\n')
        outputs.append(dict(path=str(archive),bytes=archive.stat().st_size,sha256=digest))
    print(json.dumps(outputs,indent=2))


if __name__ == '__main__':
    main()
