#!/usr/bin/env python3
"""Portable Python 3 client; no Rust, WSL or numerical libraries required."""
import argparse
import json
import os
from pathlib import Path
import time
import urllib.request
import urllib.error


class Client:
    def __init__(self, url, token):
        self.url, self.token = url.rstrip('/'), token.strip()
        # Local/LAN service traffic should not be sent through web proxy settings.
        self.opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))

    def request(self, path, data=None):
        body = None if data is None else json.dumps(data, ensure_ascii=False, allow_nan=False).encode()
        req = urllib.request.Request(self.url + path, body,
                                     {'Authorization': 'Bearer ' + self.token, 'Content-Type': 'application/json'})
        with self.opener.open(req, timeout=180) as r:
            return json.load(r)

    def submit(self, path, bits=53, threads=1, kind='conic', tolerance=None, bound='lower'):
        data = dict(input_text=Path(path).read_text(encoding='utf-8'), bits=bits, threads=threads, kind=kind)
        if kind == 'lxz':
            data.update(bound=bound)
            if tolerance is not None:
                data['tolerance'] = tolerance
        return self.request('/v1/jobs', data)

    def status(self, job):
        return self.request('/v1/jobs/' + job)

    def download(self, job, output):
        req = urllib.request.Request(self.url + '/v1/jobs/' + job + '/archive',
                                     headers={'Authorization': 'Bearer ' + self.token})
        with self.opener.open(req, timeout=180) as r, Path(output).open('xb') as f:
            import shutil
            shutil.copyfileobj(r, f)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--url', required=True)
    p.add_argument('--token-file', type=Path)
    sub = p.add_subparsers(dest='command', required=True)
    sub.add_parser('health')
    s = sub.add_parser('submit')
    s.add_argument('input', type=Path)
    s.add_argument('--kind', choices=['conic', 'lxz'], default='conic')
    s.add_argument('--bits', type=int, default=53)
    s.add_argument('--threads', type=int, default=1)
    s.add_argument('--tolerance')
    s.add_argument('--bound', choices=['lower', 'upper'], default='lower')
    s.add_argument('--wait', action='store_true')
    for name in ('status', 'download'):
        s = sub.add_parser(name)
        s.add_argument('job')
        if name == 'download':
            s.add_argument('output', type=Path)
    a = p.parse_args()
    token = a.token_file.read_text().strip() if a.token_file else os.environ.get('SDPC_TOKEN', '')
    if not token:
        p.error('provide --token-file or SDPC_TOKEN')
    client = Client(a.url, token)
    try:
        if a.command == 'health':
            result = client.request('/v1/health')
        elif a.command == 'submit':
            result = client.submit(a.input, a.bits, a.threads, a.kind, a.tolerance, a.bound)
            if a.wait:
                job = result['id']
                while result['state'] in ('queued', 'running'):
                    time.sleep(1)
                    result = client.status(job)
        elif a.command == 'status':
            result = client.status(a.job)
        else:
            client.download(a.job, a.output)
            result = dict(saved=str(a.output))
        print(json.dumps(result, ensure_ascii=False, indent=2))
    except urllib.error.HTTPError as error:
        p.exit(1, f'HTTP {error.code}: {error.read().decode()}\n')


if __name__ == '__main__':
    main()
