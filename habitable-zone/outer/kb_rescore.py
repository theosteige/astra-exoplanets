"""Re-run only discovery EPICs with a new, pre-allocated product after QLP failed."""
from kb_fetch import K, read
from kb_scan import F,run
import shutil
if __name__=='__main__':
    first=K/'first_gap_pass';first.mkdir(exist_ok=True)
    assert not (K/'prospective/freeze.json').exists()
    for e in sorted({int(r['epic'])for r in read(K/'supplement.csv')if r['spoc']=='ok'or r['tglc']=='ok'}):
        p=F/f'{e}.json'
        if p.exists() and not (first/p.name).exists():shutil.move(p,first/p.name)
    run(0,278)
