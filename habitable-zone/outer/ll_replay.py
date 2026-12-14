"""Rebuild all registered LHS 3154 results and verify their exact hashes."""
import tempfile
from ll_apply import *

CODE='e6340bac73553d8a034fbf5a228a86ec9bc85a52dda4052bdaae4cdef5d4b107'
OUTPUTS=['observations.csv','control.json','control_pair.csv','peaks.csv','events.json','injections.csv','summary.json']

def audit():
    inputs=validate(CODE);hashes={}
    for x in inputs:
        receipt=L/'D'/(filebase(x)+'.json');r=json.loads(receipt.read_bytes())
        if r['status']!=200 or r['seal']!=CODE or r['selection']!=x or not re.fullmatch(x['pattern'],r['url']):raise ValueError('record')
        if x['sha256']and x['sha256']!=r['sha256']:raise ValueError('control')
        if r['fields']['timesys']!='TDB'or r['fields']['bjdref']!=2457000:raise ValueError('time system')
        hashes[str(receipt)]=dig(receipt)
    for f in OUTPUTS:
        p=L/'screen'/f;hashes[str(p)]=dig(p)
    if (L/'integrity.json').is_file():
        u=json.loads((L/'integrity.json').read_bytes())
        if hashes!=u['hashes']or u['allocation']!=CODE:raise ValueError('drift')
    return hashes

def verify(download=False):
    hashes=audit()
    with tempfile.TemporaryDirectory(prefix='.ll-replay-',dir=Path.cwd())as d:
        dest=Path(d);folder=L/'D'
        if download:
            folder=dest/'D'
            acquire(CODE,folder,compare=L/'D')
        output=dest/'screen'
        run(CODE,folder,output)
        for f in OUTPUTS:
            if dig(output/f)!=hashes[str(L/'screen'/f)]:raise ValueError('result changed '+f)
    print('PASS. All ten authorized receipts and seven discovery files agree.', 'Fresh public copies verified.'if download else'No network required with local cache.')

if __name__=='__main__':
    if len(sys.argv)==1:verify(False)
    elif sys.argv[1:]==['--public']:verify(True)
    elif sys.argv[1:]==['--receipts']:print('PASS. Verified',len(audit()),'retained artifacts offline, no recomputation.')
    else:raise SystemExit('Use --public to download only authorized discovery and control copies.')
