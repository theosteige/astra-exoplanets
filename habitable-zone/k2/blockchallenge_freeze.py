"""Freeze the recipe for additional checks on masked discovery data."""
import json
from pathlib import Path
from acquire import stamp
from precision_freeze import dependencies
from blockchallenge import ROOT,OUT,DEST,SEAL,verify,sha,pin


def main():
    verify()
    files=dependencies([Path('blockchallenge.py'),Path('blockchallenge_freeze.py')])
    files.update([ROOT/'METHOD.md',DEST/'lock.json',DEST/'seal.json',Path('coherent.cpp'),Path('singlefold.cpp')])
    files.update(OUT/n for n in ['authorized.json','results.json','RESULTS.md','progression.csv','eligibility.csv','gap_audit.csv'])
    files.update(Path(k)for k in json.loads((OUT/'results.json').read_bytes())['products'])
    items={str(p):sha(p.read_bytes())for p in sorted(files)}
    path=ROOT/'plan.json'
    existing=json.loads(path.read_bytes())if path.exists()else {}
    q=dict(utc=existing.get('utc',stamp()),lock=SEAL,exposures='Same censored discovery products only. No other data.',
           design='Post-search supplementary stress test of all retained clocks. No timing optimization.',
           many_fade=32,pair_fade=120,many_bright=152,pair_bright=318,inputs=items)
    b=(json.dumps(q,indent=2)+'\n').encode()
    pin(path,b)
    pin(ROOT/'seal.json',(json.dumps(dict(sha256=sha(b),file=str(path)),indent=2)+'\n').encode())
    print('Seal',sha(b),'files',len(items))


if __name__=='__main__':main()
