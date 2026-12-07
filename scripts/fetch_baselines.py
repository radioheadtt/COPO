import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile
import urllib.request
IFPCA = ('ifpca/ifpca.m', 'https://www.stat.cmu.edu/~jiashun/Research/software/HCClustering/ifpca.m', '311364d9911723a61f496d3e15e2c3d0ca2e54b33adcc8d85d1f624da1281f14')
COMMIT = '699bf5e4ca1aa6cacaa345578805b553fcd98b9a'
CHIME = {'CHIME.m': 'e2712e81bcefcc479a1dc14d6c45453066e9c656a1cb64e883f387d3f41cbec2', 'clime.m': '48506489b6463b94be3382a3d830e4eb173088af29f3d367565e83cea3a1500e', 'RandIndex.m': '7580236a517874539b914a3ae050a3a57ae6891c4b94ffa78856c30bfe78b522', 'Contingency.m': '7068f5201fe710c0016032077f770af3b08c3d8a4a4f94b23c76590fecaf2870'}

def main():
    parser = argparse.ArgumentParser(description='Fetch pinned baseline source files')
    parser.add_argument('--dest', type=Path, default=Path('third_party/cache'))
    parser.add_argument('--method', choices=['all', 'ifpca', 'chime'], default='all')
    args = parser.parse_args()
    records = []
    if args.method in {'all', 'ifpca'}:
        records.append(IFPCA)
    if args.method in {'all', 'chime'}:
        records.extend(((f'chime/{name}', f'https://raw.githubusercontent.com/drjingma/gmm/{COMMIT}/{name}', sha) for name, sha in CHIME.items()))
    for relative, url, expected in records:
        path = args.dest / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            content = path.read_bytes()
        else:
            request = urllib.request.Request(url, headers={'User-Agent': 'COPO-reproducibility/1'})
            with urllib.request.urlopen(request, timeout=60) as response:
                content = response.read(2000001)
            if len(content) > 2000000:
                raise SystemExit(f'Unexpected source size: {relative}')
        actual = hashlib.sha256(content).hexdigest()
        if actual != expected:
            raise SystemExit(f'Source changed: {relative}; expected {expected}, received {actual}; no file installed')
        if not path.exists():
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
                stream.write(content)
                temp = stream.name
            os.replace(temp, path)
        print(f'Verified {relative}: {actual}')
    (args.dest / 'sources.json').write_text(json.dumps([{'path': p, 'url': u, 'sha256': s} for p, u, s in records], indent=2) + '\n')
if __name__ == '__main__':
    main()
