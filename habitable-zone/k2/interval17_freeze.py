"""No network. Check the entire opening authority against signed earlier releases."""
from interval17_guard import *
from interval17_data import links,TWO,authorized
from interval17_plan import models,predictions,ALPHA,FAMILY,STRESS,ALL
from interval17_quality import test
from acquire import stamp,sample,paths,product
PLAN=R/'registration.json';SEAL=R/'seal.json';AUTH=S/'authorization.json';RECEIPTS=S/'receipts.json'
KEYS=('FCOR','K2SFF','mission')
STAGES={'calibration':'4dcaad8f29a694271b3c24ccd7ee7b6a6c5101dac0d66333a9867351c0d24400',
   'shuffle':'886da9ef6a22bc857466ac1ffbedd0a58c3153b13f013ac57056fb8c89ef686c'}
def storage(e,k):
    if e not in TARGET or k not in KEYS:raise RuntimeError('No registration for this product')
    if k=='K2SFF':return paths(e,17,'test')
    p=A/'test'/(str(e)+('_ever17.fits.gz'if k=='FCOR'else '_17.status.npz'))
    return p,p.with_suffix('.json')
def origin():
    if AUTH.exists()or RECEIPTS.exists():raise RuntimeError('Previously released')
    for e in TARGET:
        for k in KEYS:
            for p in storage(e,k):
                if p.is_file()or p.is_symlink():raise RuntimeError('Receipt or file exists')
        for d in ('checks','test','single588_test','detector'):
            root=A/d
            for p in root.rglob('*'):
                if str(e)in str(p)and re.search('(?:_c?|ever|mast)17[._]',str(p)):raise RuntimeError('Unexpected previous file')
def assert_files(d):
    for path,h in d.items():
        p=Path(path)
        if p.is_absolute() or '..'in p.parts or p.parts[0]in ('archive','tmp')or p.is_symlink():raise ValueError(str(p))
        if digest(p)!=h:raise RuntimeError('Unverified input '+str(p))
def static():
    if not __debug__:raise RuntimeError('Assertions required')
    for p,k in STAGES.items():
        h=R/(p+'.sha256')
        assert digest(h)==k
        for s in h.read_text().splitlines():
            code,path=s.split('  ');assert digest(path)==code
    a=authorized();v=models()
    assert len(a)==45 and set(v)==set(TARGET)
    for loc in (R/'calibration/gate.json',R/'randomization/gate.json'):
        assert json.loads(loc.read_bytes())['eligible']=={str(e):True for e in TARGET}
    assert (FAMILY,STRESS,ALL,ALPHA)==(4,60,478,.01)
    sample0=sample()
    r=rows(R/'forecast.csv')
    for e,q in v.items():
        t=sample0[e];assert t.train==(6,)and t.test==(17,)and t.all==(6,17)and t.known=='False'and not t.control
        p=fixed(nominal(),'epic',e)
        assert t.tid==p['tid']and links(e)['K2SFF']=='https://archive.stsci.edu/hlsps/'+product(e,17)
        pred=[a for a in r if a['epic']==str(e)]
        assert len(pred)==len(q.k)*5
        for b,h in zip(pred,predictions(q)):
            assert all(str(g)==b[k]for k,g in h.items())
        assert not any(e==u for u,_c in POSITIVES)and e not in a and e not in NEVER
    assert len(r)==710
    test()
    print('Both rank-one C6 misses, 710 cycle-bin centers, 45 analogs, 7 positive visits, prior roles verified.')
def files():
    glob=[k for k in R.rglob('*')if k.is_file()and k not in (PLAN,SEAL)and '__pycache__'not in k.parts]
    paths0={*glob,*Path().glob('interval17_*.py'),Path('acquire.py'),D/'split.json',D/'stellar.csv',D/'history.csv',D/'sample.csv',
          OLD/'sample.csv',OLD/'PROTOCOL.md',OLD/'seal.json',OLD/'products.csv',OLD/'history.csv',OLD/'stamp_pairs.csv',
          OLD/'footprints/members.csv',OLD/'audit/returns.csv.gz',OLD/'audit/member.csv.gz',OLD/'audit/inputs.json',
          C5/'clocks.csv',C5/'controls.csv',C5/'history.json.gz',C5/'seal.json',C5/'registration.json',
          Path('findings/twovisit/sha256.json'),EARLY/'seal.json',EARLY/'OUTCOME.md',*INPUTS}
    for p in [F/'sha256.json',Path('findings/compacts_c6_status/sha256.json'),Path('findings/twovisit/sha256.json')]:
        d=json.loads(p.read_bytes());assert_files(d)
        if p.parent.name=='twovisit':
            paths0|={Path(h)for h in d if h.endswith('/controls.csv')or any('/'+str(e)+'_'+str(c)+'.npz'in h for e,c in POSITIVES)}
        else:paths0|={Path(k)for k in d}
    return {str(k):digest(k)for k in sorted(paths0)}
def register():
    origin();static();m=files();assert_files(m)
    prior=json.loads(PLAN.read_bytes())if PLAN.exists()else {}
    plan=dict(utc=prior.get('utc')or stamp(),scope='Two C6 formal misses. C17 only. No new control, no TESS, no neighboring exposure.',
         sources={e:links(e)for e in TARGET},family=FAMILY,stress=[STRESS,ALL],alpha=ALPHA,
         authorization='Require remote SHA-256 verification and explicit release after checking public priority.',
         previous=INPUTS[OLD/'registration.json'],forecast=digest(R/'forecast.csv'),protocol=digest(R/'PROTOCOL.md'),inputs=m)
    pin(PLAN,blob(plan))
    pin(SEAL,blob(dict(utc=plan['utc'],registration_sha256=digest(PLAN),forecast_sha256=plan['forecast'],
       protocol_sha256=plan['protocol'],inputs=len(m),clocks=digest(R/'clocks.csv'))))
    print('LOCK',digest(PLAN),digest(SEAL),len(m))
def verify(key):
    if not __debug__:raise RuntimeError('Assertions required')
    if not re.fullmatch('[0-9a-f]{64}',key)or digest(PLAN)!=key:raise RuntimeError('Bad forecast key')
    d=json.loads(PLAN.read_bytes());s=json.loads(SEAL.read_bytes())
    assert key==s['registration_sha256']and len(d['inputs'])==s['inputs']
    assert s['forecast_sha256']==d['forecast']==digest(R/'forecast.csv')
    assert s['protocol_sha256']==d['protocol']==digest(R/'PROTOCOL.md')
    assert d['sources']=={str(e):links(e)for e in TARGET}
    assert_files(d['inputs']);static()
    print('Verified',len(d['inputs']),key)
    return d
if __name__=='__main__':
    if sys.argv[1:]==['--check-static']:static();origin()
    elif sys.argv[1:]==['--freeze']:register()
    elif len(sys.argv)==3 and sys.argv[1]=='--check':verify(sys.argv[2])
    else:raise ValueError('Use --check SHA or --check-static')
