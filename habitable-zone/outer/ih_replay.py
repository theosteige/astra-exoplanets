"""Receipt verification, cache reconstruction, or public replay of this one registered sample."""
from ih_apply import *
import tempfile
CODE='23e414b869ac16aaeecceeeaa6e2ecdaad4919e5eb7db1f9bc22863a06f41946'
OUTPUT=['observations.csv','controls.csv','control_peaks.csv.gz','control_trials.csv','trials.csv','peaks.csv.gz','events.csv.gz','diagnostics.csv','summary.json']
DATA=Y/'discovery';SCREEN=Y/'screen';RECORD=Y/'integrity.json'
def audit():
    a,b=validate(CODE);r=receipts(CODE,DATA)
    if len(a)!=62 or len(b)!=3 or len(r)!=62:raise ValueError('receipts')
    expected={DATA/(filebase(q)+'.json')for q in a}
    for q in b:
        receipt=DATA/('report'+q['fid']+'.json');expected.add(receipt)
        if 'failure'not in json.loads(receipt.read_bytes()):expected.add(DATA/q['file'])
    expected.update(SCREEN/f for f in OUTPUT)
    h={str(t):dig(t) for t in sorted(expected)}
    if RECORD.is_file()and json.loads(RECORD.read_bytes())!=dict(allocation=CODE,files=h):raise ValueError('inventory')
    return h
def replay(public=False):
    orig=audit()
    with tempfile.TemporaryDirectory(dir=Path.cwd(),prefix='.ih-replay-')as path:
        tmp=Path(path);folder=DATA
        if public:
            folder=tmp/'discovery'
            acquire(CODE,folder,compare=DATA)
        out=tmp/'screen';execute(CODE,folder,out)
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
