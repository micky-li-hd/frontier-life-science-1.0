#!/usr/bin/env python3
"""Download or verify the exact public files used in this report."""
from pathlib import Path
import argparse,hashlib,json,time
import requests

DATA=Path('/app/analysis/data')
SOURCES=json.loads((Path(__file__).with_name('source_sources.json')).read_text())
MANIFEST=json.loads((DATA/'source_manifest.json').read_text())['files']

def sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()

def main(check_only=False):
    DATA.mkdir(parents=True,exist_ok=True)
    for name,url in SOURCES.items():
        path=DATA/name; expected=MANIFEST[name]['sha256']
        if path.exists() and sha256(path)==expected:
            print('OK',name); continue
        if check_only:
            raise SystemExit(f'MISSING_OR_CHANGED {name}')
        for attempt in range(5):
            try:
                response=requests.get(url,headers={'User-Agent':'Mozilla/5.0'},timeout=240)
                print('GET',name,response.status_code,len(response.content))
                if response.status_code==200 and hashlib.sha256(response.content).hexdigest()==expected:
                    path.write_bytes(response.content); print('SAVED',name); break
                print('hash/status mismatch; expected',expected[:16])
            except Exception as exc:
                print('RETRY',attempt+1,type(exc).__name__,str(exc)[:140])
            time.sleep(2+attempt)
        else:
            raise SystemExit(f'FAILED {name}')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true',help='only verify existing files')
    args=parser.parse_args()
    main(args.check)
