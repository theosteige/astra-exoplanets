"""Additional MEarth timing trial. Selection uses no target TESS measurements."""
from me_refine import *
from me_heads import targets
from me_tess import FZ,verify
OLD='2da8f1ba7164e1834aecb199c25e4e18036af04a03fbeba2879a1a86e55625ea'
EX=M/'extra';REG=EX/'registration.json'
def eligible(rows):
    return [x for x in rows if int(x['public_harmonic'])==0 and int(x['n2'])+int(x['nffi'])>=2]
def make():
    if REG.exists():raise FileExistsError(REG)
    first,oldfiles=verify(OLD)
    blocked={x['tic']for x in oldfiles}
    kept=eligible(getcsv('extra/nominal.csv'))
    assert len(kept)==60
    names={x['tic']for x in kept};assert len(names)==12 and not blocked&names
    for r in getcsv('component_pairs.csv'):
        assert not ((r['first']in blocked and r['second']in names)or(r['second']in blocked and r['first']in names))
    modes={x['tic']:('2min'if int(x['ntce'])>0 else'qlp')for x in kept}
    rawheads={(r['tic'],r['sector']):r for r in getcsv('extra/headers.csv')if r['product']=='qlp'and r['status']=='200'}
    out=[]
    for r in getcsv('extra/inventory.csv'):
        t=r['tic'];s=r['sector']
        if t not in names:continue
        if modes[t]=='2min':
            if r['method']!='2min':continue
            fn=r['file']
        else:
            assert r['method']=='ffi'
            if (t,s)not in rawheads:continue
            fn=rawheads[t,s]['url']
            assert fn==targets(r)['qlp']
        out.append(dict(tic=t,sector=s,mode=modes[t],file=fn,role='prospective'))
    for k in [1,27,67]:
        r=dict(tic='410153553',sector=str(k),mode='qlp')
        out.append(dict(**r,file=targets(r)['qlp'],role='retrospective'))
    assert len(out)==126 and len({(x['tic'],x['sector'])for x in out})==126
    control=next(q for q in controls()if q['tic']=='410153553')
    control['which']='QCAL'
    common=list(control)
    forecasts=[{k:x[k]for k in common}for x in kept]+[control]
    epochs=[]
    for r in forecasts:
        n,tt,sigs=series(r)
        for i,tc,sg in zip(n,tt,sigs):
            epochs.append(dict(which=r['which'],cycle=i,BJD_TDB=tc,sigma_day=sg,usable=int(sg*24.<=.7*float(r['hour']))))
    write('extra/forecast.csv',forecasts)
    write('extra/epochs.csv.gz',epochs)
    write('extra/files.csv',out)
    masks=[r for r in getcsv('derived/tces.csv')if r['tic']in names]
    write('extra/masks.csv',masks)
    prior=[];sources=[]
    for t in sorted(names):
        stem=M/'metadata'/t
        m=json.loads((stem/'metadata.json').read_bytes());raw=(stem/'exofop.json').read_bytes()
        assert sha(raw)==m['sha256']
        jj=json.loads(raw)
        public={k:m[k]for k in ['tic','host','sha256','names','planet_parameters','uploaded_files','tags','reports']}
        public.update(tois=jj.get('tois',[]),ctois=jj.get('ctois',[]),time_series=len(jj.get('time_series',[])))
        for item in m['reports']:
            b=Path(item['file']).read_bytes()
            assert sha(b)==item['sha256']
            sources.append(dict(url=item['url'],sha256=item['sha256'],content=b.decode()))
        prior.append(public)
    # Nearby bright sources with known RV planets. Same periods do not imply
    # the same object. Store pair-specific aliases for every B-component test.
    path=Path(os.environ['HIST'])/'results/ps_compact.csv'
    near=[{k:r[k]for k in ['pl_name','tic','ra','dec','pl_orbper','sy_tmag']}for r in csv.DictReader(path.open())if r['tic']in ('440109725','189576919')]
    if len(near)!=5:raise ValueError(near)
    details=dict(prior=prior,reports=sources,nearby=near,ps_digest=sha(path.read_bytes()),aliases=[])
    for r in forecasts:
        for v in near:
            if (r['tic'],v['tic'])not in {('440109718','440109725'),('189576909','189576919')}:continue
            ratio=float(r['period'])/float(v['pl_orbper'])
            err,i,j=min((abs(ratio*j/i-1.),i,j)for i in range(1,7)for j in range(1,7))
            if err<.003:details['aliases'].append(dict(which=r['which'],neighbor=v['pl_name'],i=i,j=j,error=err))
    put(EX/'prior.json',(json.dumps(details,indent=1,sort_keys=True)+'\n').encode())
    print(len(out),len(epochs),len(masks),Counter(x['sign']for x in kept),details['aliases'])
if __name__=='__main__':make()
