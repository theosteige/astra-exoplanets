"""Replay the signed study and separate missing-control diagnostic, limited to its 26 URLs."""
from uf_apply import *
import tempfile
CODE='14606bb6e5d5ed74108b673a33a63f9829b739312efa6fc2ad39d4e170fea913'
OUTPUT=['observations.csv','control.json','peaks.csv.gz','trials.csv','injections.csv','summary.json']

def diagnostic(folder):
    c=load(CODE,folder)[44898913]
    stats=[];ok=[]
    for x,A,z in c:
        v=prep(x,A)
        if v:ok.append(v)
        stats.append(dict(sector=x['sector'],n=len(A['time']),finite_ap=int(np.isfinite(A['cal_aper_flux']).sum()),
                          finite_psf=int(np.isfinite(A['cal_psf_flux']).sum()),clean=len(v['t'])if v else 0))
    if [v['sec']for v in ok]!=[4,5,31]:raise ValueError('unexpected control')
    u=next(r for r in json.loads((Q/'controls.json').read_bytes())['retrospective']if r['tic']=='44898913')
    t=fixed(ok,u['P'],u['E'],u['hours']/24.,float(u['star']['rad']))
    return dict(note='Post hoc three-sector control diagnostic only. The full preregistered calibration failed.',visits=stats,fixed=t)
def audit():
    h={}
    for x in verify(CODE):
        f=DATA/(stem(x)+'.json');z=json.loads(f.read_bytes())
        if z['status']!=200 or z['job']!=x or z['allocation']!=CODE:raise ValueError('receipt')
        if x['control_sha']and z['sha256']!=x['control_sha']:raise ValueError('historical control')
        h[str(f)]=dig(f)
    for f in [Q/'screen'/p for p in OUTPUT]+[Q/'control_diagnostic.json']:h[str(f)]=dig(f)
    if (Q/'integrity.json').exists()and json.loads((Q/'integrity.json').read_bytes())!=dict(allocation=CODE,files=h):raise ValueError('inventory')
    return h
def verify_study(public=False):
    orig=audit()
    with tempfile.TemporaryDirectory(dir=Path.cwd(),prefix='.uf-replay-')as path:
        tmp=Path(path);folder=DATA
        if public:
            folder=tmp/'discovery'
            acquire(CODE,folder,compare=DATA)
        out=tmp/'screen';run(CODE,folder,out)
        for p in OUTPUT:
            if dig(out/p)!=orig[str(Q/'screen'/p)]:raise ValueError('replay mismatch '+p)
        if diagnostic(folder)!=json.loads((Q/'control_diagnostic.json').read_bytes()):raise ValueError('diagnostic mismatch')
    print('PASS. 26 original products, six results, and separate control diagnostic.', 'Public re-download.'if public else'Local discovery cache.')
if __name__=='__main__':
    if sys.argv[1:]==['--public']:verify_study(True)
    elif sys.argv[1:]==['--receipts']:print('PASS.',len(audit()),'retained artifacts checked offline. No reanalysis.')
    elif len(sys.argv)==1:verify_study()
    else:raise SystemExit('Pass --public for exact archival re-download of the original training products only.')
