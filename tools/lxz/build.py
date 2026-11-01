"""Build the exact LXZ input helpers; the SDPX solver is built separately."""
from pathlib import Path
import os
import shlex
import subprocess

ROOT = Path(__file__).resolve().parent


def build():
    out = ROOT / 'build'
    out.mkdir(exist_ok=True)
    compiler = shlex.split(os.environ.get('CXX', 'c++'))
    prefix = os.environ.get('GMP_PREFIX', '/opt/homebrew' if Path('/opt/homebrew/include/gmpxx.h').exists() else '/usr')
    flags = ['-O3', '-std=c++20', '-Wall', '-Wextra', '-Wpedantic',
             '-I'+prefix+'/include', '-L'+prefix+'/lib']
    for source, name in [('prepare_main.cpp', 'lxz-prepare'), ('certify_main.cpp', 'lxz-certify')]:
        subprocess.run(compiler + flags + [str(ROOT/'src'/source), '-o', str(out/name), '-lgmpxx', '-lgmp'], check=True)
    return out


if __name__ == '__main__':
    print(build())
