"""Focused HTTP/CLI regression, using actual Float64 and MPFR LXZ solves."""
import argparse
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import threading
import time
import urllib.error
import zipfile
from client import Client
from server import Jobs, serve, stop_process


def require(value, message):
    if not value:
        raise RuntimeError(message)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--binary', required=True, type=Path)
    p.add_argument('--work', required=True, type=Path)
    a = p.parse_args()
    a.work.mkdir(parents=True, exist_ok=False)
    jobs = Jobs(a.binary, Path(__file__).parent.parent / 'lxz/lxz.py', a.work / 'jobs', timeout=120)
    server = serve(jobs, 'test-token-' * 5, port=0)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    client = Client(f'http://127.0.0.1:{server.server_port}', server.token)
    cases = []
    try:
        try:
            Client(client.url, 'wrong').request('/v1/health')
            raise RuntimeError('unauthorized access allowed')
        except urllib.error.HTTPError as error:
            require(error.code == 401, 'wrong authentication status')
        model = dict(P=dict(m=1,n=1,colptr=[0,0],rowval=[],nzval=[]), q=[1],
                     A=dict(m=3,n=1,colptr=[0,1],rowval=[1],nzval=[-math.sqrt(2)]),
                     b=[1,0,2], cones=[dict(PSDTriangleConeT=2)], settings=dict(verbose=False))
        path = a.work / 'model.json'
        path.write_text(json.dumps(model))
        first = client.submit(path)
        cases.append(first)
        model['settings']['max_iter'] = 1
        fail = a.work / 'incomplete.json'
        fail.write_text(json.dumps(model))
        cases.append(client.submit(fail))
        lxz = a.work / 'sqrt2.lxz'
        lxz.write_text('LXZSDP 1\n1 4 1 4 2\n2 0\n3\n1\n2 0 0 1\n1 0 1\n2 0 1\n')
        cases.append(client.submit(lxz, kind='lxz', bits=53, tolerance='1e-7'))
        cases.append(client.submit(lxz, kind='lxz', bits=256, tolerance='1e-30'))
        for item in cases:
            deadline = time.monotonic() + 150
            while client.status(item['id'])['state'] in ('queued','running'):
                require(time.monotonic() < deadline, 'test deadline exceeded')
                time.sleep(.1)
        final = [client.status(c['id']) for c in cases]
        require(final[0]['solver_status'] == 'Solved' and final[0]['accepted'] is None,
                'raw conic solve must not imply independent acceptance')
        require(final[1]['solver_status'] != 'Solved' and final[1]['exit_code'] == 2,
                'incomplete native result lost or promoted')
        for item in final[2:]:
            require(item['accepted'] is True, 'LXZ independent verification failed: '+str(item))
        for left, right in zip(final, final[1:]):
            require(left['finished_at'] <= right['started_at'], 'jobs overlapped')
        for i, item in enumerate(final):
            archive = a.work / f'result-{i}.zip'
            client.download(item['id'], archive)
            with zipfile.ZipFile(archive) as z:
                require(z.testzip() is None, 'download CRC failed')
                require('stderr.log' in z.namelist() and 'job.json' in z.namelist(), 'logs missing')
                saved = json.loads(z.read('job.json'))
                require(saved == item, 'downloaded job status differs')
                solution = json.loads(z.read('solution.json' if i < 2 else 'lxz/solve/solution.json'))
                if i == 0:
                    require(abs(float(solution['x'][0]) + math.sqrt(2)) < 1e-7, 'known small optimum differs')
                if i == 3:
                    require('lxz/solve/exact-verified.json' in z.namelist(), 'MPFR certificate missing')
        try:
            client.request('/v1/jobs', dict(kind='conic', bits=100, input_text=path.read_text()))
            raise RuntimeError('unsupported precision accepted')
        except urllib.error.HTTPError as error:
            require(error.code == 400, 'bad precision did not return 400')
        # An external LXZ helper can create a new session; timeout cleanup must still reach it.
        child_file = a.work / 'child.pid'
        program = ('import subprocess,sys,time; p=subprocess.Popen([sys.executable,"-c",'
                   '"import time;time.sleep(60)"],start_new_session=True);'
                   'open(sys.argv[1],"w").write(str(p.pid));time.sleep(60)')
        process = subprocess.Popen([sys.executable,'-c',program,str(child_file)], start_new_session=True)
        try:
            deadline = time.monotonic()+5
            while not child_file.exists():
                require(time.monotonic()<deadline, 'child setup timeout')
                time.sleep(.05)
            child_pid = int(child_file.read_text())
            stop_process(process)
            state = subprocess.run(['ps','-o','stat=','-p',str(child_pid)], capture_output=True,text=True).stdout.strip()
            require(not state or state.startswith('Z'), 'orphan helper remains running')
        finally:
            if process.poll() is None:
                stop_process(process)
        summary = dict(passed=True, cases=final, authentication=True, serial_queue=True,
                       incomplete_status_preserved=True, mpfr_exact_certificate=True,
                       download_roundtrip=True, precision_rejection=True, descendant_cleanup=True)
        (a.work/'checks.json').write_text(json.dumps(summary,indent=2))
        print(json.dumps(summary,indent=2))
    finally:
        server.shutdown()
        server.server_close()
        jobs.close()


if __name__ == '__main__':
    main()
