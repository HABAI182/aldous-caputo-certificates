"""Restore the official distribution offline. The codec never executes pickle data."""
from pathlib import Path
import argparse, json, sys, subprocess
from compact import restore, digest, check

ROOT = Path(__file__).resolve().parents[1]

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--all',action='store_true',help='include the three optional alternate files')
    ap.add_argument('--verify',action='store_true',help='run exact, secondary and control jobs after restoration')
    a = ap.parse_args()
    rows=json.loads((ROOT/'scripts/distribution.json').read_text(encoding='utf-8'))
    out=ROOT/'certificates'
    out.mkdir(exist_ok=True)
    jobs=[]
    for row in rows:
        if row['optional'] and not a.all: continue
        name=row['file']
        path=out/name
        if 'archive' in row:
            arc=ROOT/'packed'/row['archive']
            restore(arc,path,row['sha256'],row['bytes'],row['packed_sha256'])
        else:
            check(path.stat().st_size==row['bytes'] and digest(path)==row['sha256'],name+' differs')
        print('SHA-256 OK',name,flush=True)
        jobs.extend(row['jobs'])
    if a.verify:
        return subprocess.call([sys.executable,'-B',str(ROOT/'scripts/reproduce.py'),'--no-download','--only',*jobs])
    return 0

if __name__=='__main__':
    sys.exit(main())
