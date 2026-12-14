"""Receipt verification, cache reconstruction, or public replay of this one registered sample."""
from xg_apply import *
import tempfile
import xg_supplement
CODE='0008db3702d87fd44c8d9a1fca64d5b243d17c43baab729f19bbc3366f3112de'
OUTPUT=['observations.csv','controls.csv','control_peaks.csv.gz','control_trials.csv','trials.csv','peaks.csv.gz','events.csv.gz','diagnostics.csv','instrument.csv.gz','summary.json']
DATA=Y/'discovery';SCREEN=Y/'screen';RECORD=Y/'integrity.json'
def audit():
    a,b=validate(CODE);r=receipts(CODE,DATA)
    if len(a)!=59 or len(b)!=4 or len(r)!=59:raise ValueError('receipts')
    expected={DATA/(filebase(q)+'.json')for q in a}
    for q in b:
        receipt=DATA/('report'+q['fid']+'.json');expected.add(receipt)
        if 'failure'not in json.loads(receipt.read_bytes()):expected.add(DATA/q['file'])
    expected.update(SCREEN/f for f in OUTPUT)
    extra=Y/'supplement'
    if dig(extra/'precheck.json')!='b6683974b482a76790f447b7959355aa70508178ba11fded2c1ff71259a97142':raise ValueError('supplement')
    if json.loads((extra/'precheck.json').read_bytes())['sha256']!=dig(Path('xg_supplement.py')):raise ValueError('alias code')
    expected.update([extra/'precheck.json',extra/'aliases.csv',Path('xg_supplement.py')])
    h={str(t):dig(t) for t in sorted(expected)}
    if RECORD.is_file()and json.loads(RECORD.read_bytes())!=dict(allocation=CODE,files=h):raise ValueError('inventory')
    return h
def replay(public=False):
    orig=audit()
    with tempfile.TemporaryDirectory(dir=Path.cwd(),prefix='.xg-replay-')as path:
        tmp=Path(path);folder=DATA
        if public:
            folder=tmp/'discovery'
            acquire(CODE,folder,compare=DATA)
        out=tmp/'screen';execute(CODE,folder,out)
        alias=tmp/'aliases.csv';write(alias,xg_supplement.check(out))
        if dig(alias)!=orig[str(Y/'supplement'/'aliases.csv')]:raise ValueError('alias mismatch')
        for name in OUTPUT:
            if dig(out/name)!=orig[str(SCREEN/name)]:raise ValueError('changed '+name)
    print('PASS.',len(orig),'receipts and products including',len(OUTPUT),'reproduced result tables.', 'Public re-download.' if public else'Local discovery cache.')
if __name__=='__main__':
    if sys.argv[1:]==['--public']:replay(True)
    elif sys.argv[1:]==['--receipts']:
        if not RECORD.is_file():raise ValueError('missing inventory')
        print('PASS.',len(audit()),'retained items verified. No measurements queried or reanalyzed.')
    elif len(sys.argv)==1:replay()
    else:raise SystemExit('Pass --receipts or --public to verify the supplied archive or to reproduce discovery scoring.')
