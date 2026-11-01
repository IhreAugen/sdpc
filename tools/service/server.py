#!/usr/bin/env python3
"""Single-worker, authenticated job service for the existing SDPX CLI (POSIX host)."""
import argparse
import fcntl
import hashlib
import hmac
import json
import os
from pathlib import Path
import queue
import re
import secrets
import signal
import subprocess
import sys
import threading
import time
import uuid
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

BITS = (53, 128, 256, 512, 768, 1024)
TERMINAL = ("completed", "error", "timed_out", "interrupted")
HERE = Path(__file__).resolve().parent


def write_json(path, value):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False))
    temp.replace(path)


def sha(path):
    with path.open('rb') as file:
        return hashlib.file_digest(file, 'sha256').hexdigest()


def stop_process(process):
    """Also terminate LXZ helpers which start their own process sessions."""
    if process.poll() is not None:
        return
    try:
        os.killpg(process.pid, signal.SIGSTOP)
    except ProcessLookupError:
        return
    children = {process.pid}
    rows = subprocess.check_output(['ps', '-axo', 'pid=,ppid='], text=True)
    pairs = [tuple(map(int, row.split())) for row in rows.splitlines()]
    while True:
        more = {pid for pid, parent in pairs if parent in children} - children
        if not more:
            break
        children.update(more)
    for pid in children - {process.pid}:
        try:
            os.kill(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    try:
        os.killpg(process.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    process.wait()


class Jobs:
    def __init__(self, binary, adapter, root, threads=4, timeout=900, pending=4):
        self.binary, self.adapter, self.root = binary.resolve(), adapter.resolve(), root.resolve()
        self.root.mkdir(parents=True, exist_ok=True, mode=0o700)
        self.lockfile = (self.root / 'service.lock').open('a')
        fcntl.flock(self.lockfile, fcntl.LOCK_EX | fcntl.LOCK_NB)
        self.binary_sha = sha(self.binary)
        self.threads, self.timeout = threads, timeout
        self.queue = queue.Queue(maxsize=pending)
        self.lock = threading.RLock()
        self.closing = threading.Event()
        self.active = None
        for p in self.root.glob('*/job.json'):
            d = json.loads(p.read_text())
            if d['state'] not in TERMINAL:
                d.update(state='interrupted', accepted=None, error='service restarted; not resumed')
                write_json(p, d)
        self.worker = threading.Thread(target=self.work, daemon=True)
        self.worker.start()

    def submit(self, data):
        if not isinstance(data, dict) or set(data) - {'kind', 'input_text', 'bits', 'threads', 'tolerance', 'bound'}:
            raise ValueError('unknown request fields')
        kind = data.get('kind', 'conic')
        bits, threads = data.get('bits', 53), data.get('threads', 1)
        if type(bits) is not int or bits not in BITS:
            raise ValueError('unsupported precision; use 53,128,256,512,768,1024')
        if type(threads) is not int or not 1 <= threads <= self.threads:
            raise ValueError(f'threads must be 1..{self.threads}')
        text = data.get('input_text')
        if kind not in ('conic', 'lxz') or not isinstance(text, str):
            raise ValueError('kind must be conic/lxz and input_text must contain the input file')
        if kind == 'conic':
            model = json.loads(text)
            if not isinstance(model, dict) or not {'P', 'q', 'A', 'b', 'cones'} <= model.keys():
                raise ValueError('expected a conic JSON problem')
            if 'tolerance' in data or 'bound' in data:
                raise ValueError('conic tolerances belong in input settings, which are preserved')
        else:
            from decimal import Decimal
            tol = data.get('tolerance', '1e-7' if bits == 53 else '1e-100')
            if not isinstance(tol, str) or not Decimal(tol).is_finite() or not 0 < Decimal(tol) < 1:
                raise ValueError('tolerance must be a decimal string strictly between 0 and 1')
            if data.get('bound', 'lower') not in ('lower', 'upper'):
                raise ValueError('invalid bound')
            if not text.startswith('LXZSDP 1'):
                raise ValueError('expected LXZSDP 1 input')
            data['tolerance'] = tol
        with self.lock:
            if self.closing.is_set() or self.queue.full():
                raise queue.Full
            job_id = uuid.uuid4().hex
            directory = self.root / job_id
            directory.mkdir(mode=0o700)
            input_path = directory / ('input.json' if kind == 'conic' else 'model.lxz')
            input_path.write_text(text)
            request = {k: v for k, v in data.items() if k != 'input_text'}
            request.update(kind=kind, bits=bits, threads=threads)
            write_json(directory / 'request.json', request)
            meta = dict(id=job_id, state='queued', accepted=None, solver_status=None,
                        kind=kind, precision_bits=bits, threads=threads,
                        input_sha256=sha(input_path), binary_sha256=self.binary_sha,
                        submitted_at=time.time())
            write_json(directory / 'job.json', meta)
            self.queue.put_nowait(job_id)
            return meta

    def get(self, job_id):
        if not re.fullmatch('[0-9a-f]{32}', job_id):
            raise FileNotFoundError
        with self.lock:
            return json.loads((self.root / job_id / 'job.json').read_text())

    def save(self, directory, meta):
        with self.lock:
            write_json(directory / 'job.json', meta)

    def work(self):
        while not self.closing.is_set():
            try:
                job_id = self.queue.get(timeout=.2)
            except queue.Empty:
                continue
            directory = self.root / job_id
            meta = self.get(job_id)
            request = json.loads((directory / 'request.json').read_text())
            try:
                meta.update(state='running', started_at=time.time())
                self.save(directory, meta)
                common = ['--binary', str(self.binary), '--bits', str(request['bits']),
                          '--threads', str(request['threads'])]
                if request['kind'] == 'conic':
                    command = [str(self.binary), str(directory / 'input.json'), '--precision',
                               str(request['bits']), '--threads', str(request['threads']),
                               '--output', str(directory / 'solution.json')]
                else:
                    command = [sys.executable, str(self.adapter), 'run', str(directory / 'model.lxz'),
                               str(directory / 'lxz'), *common, '--seconds', str(self.timeout),
                               '--tolerance', request['tolerance'], '--bound', request.get('bound', 'lower')]
                env = {k: v for k, v in os.environ.items() if not k.startswith('SDPX_')}
                env.update(VECLIB_MAXIMUM_THREADS='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
                           SDPX_RECEIPT=str(directory / 'receipt.json'))
                write_json(directory / 'execution.json', dict(command=command, watchdog_seconds=self.timeout))
                with (directory / 'stdout.log').open('w') as out, (directory / 'stderr.log').open('w') as err:
                    with self.lock:
                        if self.closing.is_set():
                            raise RuntimeError('service stopping')
                        process = subprocess.Popen(command, stdout=out, stderr=err, env=env, start_new_session=True)
                        self.active = process
                    try:
                        code = process.wait(timeout=self.timeout)
                    except subprocess.TimeoutExpired:
                        stop_process(process)
                        code = process.returncode
                        meta['state'] = 'timed_out'
                    finally:
                        with self.lock:
                            self.active = None
                meta['exit_code'] = code
                solution = directory / ('solution.json' if request['kind'] == 'conic' else 'lxz/solve/solution.json')
                if solution.exists():
                    meta['solver_status'] = json.loads(solution.read_text()).get('status')
                if request['kind'] == 'lxz' and (directory / 'lxz/solve/result.json').exists():
                    result = json.loads((directory / 'lxz/solve/result.json').read_text())
                    meta['acceptance_status'] = result.get('status')
                    meta['accepted'] = result.get('accepted') is True and code == 0
                # Direct conic results have no independent audit: accepted remains null.
                if self.closing.is_set():
                    meta.update(state='interrupted', accepted=None)
                elif meta['state'] != 'timed_out':
                    meta['state'] = 'completed' if solution.exists() and code in (0, 2) else 'error'
                if meta['state'] in ('error', 'timed_out'):
                    meta['accepted'] = False
            except Exception as error:
                meta.update(state='interrupted' if self.closing.is_set() else 'error',
                            accepted=False, error=f'{type(error).__name__}: {error}')
            finally:
                meta['finished_at'] = time.time()
                self.save(directory, meta)
                self.queue.task_done()

    def close(self):
        self.closing.set()
        with self.lock:
            if self.active:
                stop_process(self.active)
        self.worker.join(timeout=10)
        for p in self.root.glob('*/job.json'):
            d = json.loads(p.read_text())
            if d['state'] not in TERMINAL:
                d.update(state='interrupted', accepted=None)
                write_json(p, d)
        self.lockfile.close()


class Handler(BaseHTTPRequestHandler):
    server_version = 'sdpc-service/1'
    def log_message(self, *args):
        pass  # Avoid putting credentials or user paths in an access log.

    def reply(self, status, data):
        body = json.dumps(data, ensure_ascii=False, allow_nan=False).encode()
        self.send_response(status)
        self.send_header('Content-Type', 'application/json; charset=utf-8')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def authorized(self):
        if not hmac.compare_digest(self.headers.get('Authorization', '').encode(), ('Bearer ' + self.server.token).encode()):
            self.reply(401, {'error': 'valid Bearer token required'})
            return False
        return True

    def do_POST(self):
        if not self.authorized():
            return
        if self.path != '/v1/jobs':
            return self.reply(404, {'error': 'not found'})
        try:
            length = int(self.headers.get('Content-Length', '0'))
            if not 0 < length <= self.server.max_bytes:
                return self.reply(413, {'error': 'input missing or exceeds upload limit'})
            if not self.server.uploads.acquire(blocking=False):
                return self.reply(429, {'error': 'too many uploads'})
            try:
                self.connection.settimeout(120)
                body = self.rfile.read(length)
                if len(body) != length:
                    raise ValueError('incomplete upload')
                data = json.loads(body)
                result = self.server.jobs.submit(data)
            finally:
                self.server.uploads.release()
            self.reply(202, result)
        except queue.Full:
            self.reply(429, {'error': 'queue full; retry later'})
        except (ValueError, TypeError, ArithmeticError) as error:
            self.reply(400, {'error': str(error)})

    def do_GET(self):
        if self.path == '/':
            body = (HERE / 'index.html').read_bytes()
            self.send_response(200)
            self.send_header('Content-Type', 'text/html; charset=utf-8')
            self.send_header('Content-Length', str(len(body)))
            self.end_headers()
            return self.wfile.write(body)
        if not self.authorized():
            return
        if self.path == '/v1/health':
            return self.reply(200, dict(service='sdpc', protocol=1, precisions=BITS,
                                       binary_sha256=self.server.jobs.binary_sha,
                                       max_threads=self.server.jobs.threads, queued=self.server.jobs.queue.qsize()))
        match = re.fullmatch('/v1/jobs/([0-9a-f]{32})(/archive)?', self.path)
        if not match:
            return self.reply(404, {'error': 'not found'})
        job_id, archive = match.groups()
        try:
            meta = self.server.jobs.get(job_id)
        except FileNotFoundError:
            return self.reply(404, {'error': 'unknown job'})
        if not archive:
            return self.reply(200, meta)
        if meta['state'] not in TERMINAL:
            return self.reply(409, {'error': 'job still queued or running'})
        directory = self.server.jobs.root / job_id
        # Independent temporary stream per download; no shared archive mutation.
        import tempfile
        with tempfile.TemporaryFile() as file:
            with zipfile.ZipFile(file, 'w', compression=zipfile.ZIP_DEFLATED) as z:
                for p in sorted(directory.rglob('*')):
                    if p.is_file() and not p.is_symlink():
                        z.write(p, p.relative_to(directory))
            size = file.tell()
            file.seek(0)
            self.send_response(200)
            self.send_header('Content-Type', 'application/zip')
            self.send_header('Content-Disposition', f'attachment; filename="{job_id}.zip"')
            self.send_header('Content-Length', str(size))
            self.end_headers()
            import shutil
            shutil.copyfileobj(file, self.wfile)


def serve(jobs, token, host='127.0.0.1', port=8765, max_bytes=128 * 1024 * 1024):
    server = ThreadingHTTPServer((host, port), Handler)
    server.jobs, server.token, server.max_bytes = jobs, token, max_bytes
    server.uploads = threading.BoundedSemaphore(2)
    return server


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--binary', type=Path, required=True)
    p.add_argument('--adapter', type=Path, default=HERE.parent / 'lxz/lxz.py')
    p.add_argument('--jobs', type=Path, default=Path('sdpc-jobs'))
    p.add_argument('--token-file', type=Path, default=Path('sdpc-token.txt'))
    p.add_argument('--host', default='127.0.0.1')
    p.add_argument('--port', type=int, default=8765)
    p.add_argument('--max-threads', type=int, default=4)
    p.add_argument('--timeout', type=float, default=900)
    a = p.parse_args()
    if not 1 <= a.max_threads <= 4 or not 0 < a.timeout <= 86400:
        p.error('max-threads must be 1..4; timeout must be 0..86400 seconds')
    if not a.token_file.exists():
        fd = os.open(a.token_file, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(fd, 'w') as f:
            f.write(secrets.token_urlsafe(32) + '\n')
    token = a.token_file.read_text().strip()
    if len(token) < 32 or not token.isascii():
        p.error('token must contain at least 32 ASCII characters')
    jobs = Jobs(a.binary, a.adapter, a.jobs, a.max_threads, a.timeout)
    server = serve(jobs, token, a.host, a.port)
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))
    print(f'sdpc: http://{a.host}:{server.server_port}; token: {a.token_file.resolve()}', flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        jobs.close()


if __name__ == '__main__':
    main()
