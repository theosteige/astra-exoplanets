"""Create a read-only forecast and require a remote record before test access."""
from protocol import *
from cutout import endpoint
from acquisition import REMOTE,hashed
from habitability import estimates
import os,re,subprocess
H=Path('forecasts');V=Path('reserve');REPO=Path('../astra-exoplanets')
CODE='PLAN.md TEST_RULE.md roster.csv roles.csv.gz split.json split.sha256 geography.py acquisition.py scan.py diagnose.py evaluate.py detector.py excursions.py normalize.py phase_grid.cpp profile_kernel.cpp matched.cpp build.sh phase_test.sh cutout.py clocks.py protocol.py photometry.py confirm_training.py scene.py model.py habitability.py seal_forecast.py reserve.py tars_controls.py tars_probe.py priority_mask.py cameras.py'.split()
def encode(obj):return (json.dumps(obj,allow_nan=False,indent=1,default=lambda x:x.item())+'\n').encode()
def camera_controls(q):
    ctrls=sorted({int(z[0])for e in q['events']for z in e['control']})
    proof={}
    for g in ctrls:
        p,m=paths(g)
        if not p.exists():p=F/f'train/{g}.npz';m=p.with_suffix('.json')
        info=read(m);h=info.get('extraction_sha256',info.get('npz_sha256'))
        assert sha(p)==h
        proof[str(g)]=dict(meta=sha(m),npz=h,old='extraction_sha256'in info)
    return proof
def check_prior(tic):
    b=Path('priority')/str(tic)
    s=read(b/'scan.json');a=read(b/'annex.json');j=read(b/'dr4.json')
    assert s['ps']==s['toi']==s['local_hits']==[]and s['html_complete']
    assert s['arxiv']['n']==0 and s['datacite']['n']==0 and s['zenodo']['n']==0
    assert a['datacite_all']['n']==0 and a['zenodo_more']['n']==0
    assert a['community']==['0']and not a['fop_tags']and not a['files']
    assert not any(a['fop'][x]for x in ['tois','ctois','planet_parameters','files','time_series'])
    assert not a.get('extra_hits')and not a.get('arxiv_extra')
    assert all(v['known_empty']and not v['rows']for v in read(b/'arxiv_site.json'))
    known={71274837:['1975NuPhA.244..462B']}
    x=read(b/'scix.json')
    assert x['count']==len(known.get(tic,[]))and x['first_bibcodes']==known.get(tic,[])
    if tic==71274837:assert read(b/'scix_lp.json')['count']==0
    assert not j['vari_eclipsing_binary']['rows']and not j['vari_eclipsing_binary']['incomplete']
    assert not j['vari_planetary_transit']['rows']and not j['vari_planetary_transit']['incomplete']
    assert not j['gaia_exoplanet_candidates']['rows']
    if (b/'gaia_focus.json').exists():
        extra=read(b/'gaia_focus.json')
        for k in ['gaia_exoplanet_candidates','vari_eclipsing_binary','vari_planetary_transit']:
            assert not extra[k]['rows']
    f=b/'rationale.md';assert f.exists()and len(f.read_text())>140
    return b
def plan(idx,ii):
    w=jobs();g=list(w)[idx-1];r,ls=w[g]
    assert r.survey_id==idx
    assert not any(V.glob(f'{g}*'))and not(H/f'{g}.json').exists()
    assert len(list(H.glob('*.json')))<20
    q=saved(g,'checks');a=q['tests'][ii];tic=int(q['metrics']['tic'])
    assert a['sign']==1 and a['rp']<=2.5 and r.p_venus<=a['period']<=r.p_mars
    b=check_prior(tic)
    src=read(paths(g)[1]);assert src['ids']==[tic]and not src['skip'] and src['split']==SPLIT
    timeline=pd.read_csv('roles.csv.gz');reserve=timeline[(timeline.survey_id==idx)&(timeline.role_code=='R')]
    api=read(b/'tesscut_metadata.json')['results']
    choices={(int(a['sector']),int(a['camera']),int(a['ccd']))for a in api}
    dst=[];unavailable=[]
    for row in reserve.itertuples(index=False):
        assert row.source_id==g and row.sec>max(z[0]for z in ls)
        args=row.sec,row.cam,row.ccd
        if args not in choices:unavailable.append(row.sec);continue
        dst.append(dict(sec=row.sec,cam=row.cam,ccd=row.ccd,url=endpoint(r,row.sec)))
    assert len(dst)>=2
    clock=read_training(f'timing/{g}_{ii}.json.gz');assert clock['g']==g and clock['tic']==tic
    z=clock['test_clock'];assert z['period']==a['period']and z['epoch']==a['epoch']and z['dur']==a['dur']and z['sign']==1
    assert z['edge_mass']<.05
    v=clock['opposite'];assert v['sign']==-1
    opp=dict(period=v['period'],epoch=v['epoch'],dur=v['duration'],sign=-1,rank=v['rank'])
    files=list(map(Path,CODE))+list(paths(g))+[Path(f'scores/{g}.json.gz'),Path(f'checks/{g}.json.gz'),Path(f'timing/{g}_{ii}.json.gz'),Path(f'timing/{g}_{ii}.extraction.json.gz'),Path(f'cut_checks/{g}_{ii}.json.gz'),Path(f'scenes/{g}_{ii}.json.gz'),Path(f'excursions/{g}_{ii}.json.gz'),Path('metadata/prior_mask.json'),Path('protocol_control.json.gz'),Path('clock_control.json.gz'),Path('clock_check.py')]
    for k in ['records.py','annex.py','catalog.py','gaia_focus.py','textcheck.py']:files.append(Path(k))
    files.extend(sorted(p for p in b.iterdir()if p.is_file()))
    det=sorted(Path('.').glob(f'detector_*/{g}_{ii}.json.gz'));assert len(det)>=1
    files.extend(det)
    ctrl=camera_controls(read_training(det[-1]))
    inputs=[]
    for s,c,h,k in ls:
        if str(s)not in src['sectors']:continue
        d=src['sectors'][str(s)];assert d['role']==k
        inputs.append(dict(sec=s,cam=c,ccd=h,role=k,sha256=d['sha256'],url=d['url']))
        if k=='D':
            f=Path(f'cameras/{s}_{c}.npz')
            if f.exists():files.append(f)
        f=C/f'{g}_{s}.npz'
        if f.exists():
            m=read(f.with_suffix('.json'));assert m['split']==SPLIT and m['role']==k and sha(f)==m['sha256']
            files+= [f,f.with_suffix('.json')]
    assert len(inputs)==len(src['sectors'])
    static=read_training(f'scenes/{g}_{ii}.json.gz')
    for sc in static['sector']:
        for ent in sc['prf']:
            p=Path('models')/ent['file'];assert sha(p)==ent['sha256'];files.append(p)
    proof={p.as_posix():sha(p)for p in sorted(set(files))}
    total=len(list(H.glob('*.json')))+1
    role=dict(ordinal=total,maximum=20,survey_id=idx,trial_index=ii,tic=tic,source_id=g,
              discovery=inputs,tests=dst,no_matching_geometry=unavailable,training_model=dict(depth=a['depth'],rp=a['rp'],flux=a['flux'],z=a['adjusted']),
              star={k:getattr(r,k)for k in ['ra','dec','pmra','pmdec','tmag','rad','mass','teff','lum','p_venus','p_mars']},
              working_models=estimates(r,tic,a['period'],a['depth']),gaussian_norm=coefficient_scale(r.tmag),clock=z,
              timings=predictions(z,2500.,4640.),opposite=opp,rule=Path('TEST_RULE.md').read_text(),rationale=(b/'rationale.md').read_text(),
              hashes=proof,compiled={k:sha(k)for k in ['matched.so','test_grid.so']},detector_refs=ctrl,guard_split=SPLIT,split_commit=REMOTE,utc=utc())
    return role
def freeze(idx,ii,dry=False):
    q=plan(idx,ii);g=q['source_id'];payload=encode(q);h=hashed(payload);H.mkdir(exist_ok=True)
    f=H/f'{g}.json'
    if not dry:
        with f.open('xb')as fp:fp.write(payload)
        with f.with_suffix('.sha256').open('x')as fp:fp.write(h+'  '+str(f)+'\n')
    print('DRY-RUN'if dry else 'FORECAST',q['ordinal'],q['tic'],str(f),h,len(payload),'R',[a['sec']for a in q['tests']],q['utc'],flush=True)
    return q
def verify_record(g,check_remote=None,compiled=True):
    f=H/f'{g}.json';m=f.with_suffix('.sha256');v=read(f)
    assert sha(f)==m.read_text().split()[0]and v['guard_split']==SPLIT and v['split_commit']==REMOTE and v['source_id']==g
    if compiled:
        for key,h in v['compiled'].items():assert sha(key)==h,key
    for key,h in v['hashes'].items():assert sha(key)==h,key
    w=jobs();r,ls=w[g]
    roles=pd.read_csv('roles.csv.gz')
    assigned={(row.sec,row.cam,row.ccd)for row in roles[(roles.source_id==g)&(roles.role_code=='R')].itertuples()}
    for a in v['tests']:
        assert (a['sec'],a['cam'],a['ccd'])in assigned and a['url']==endpoint(r,a['sec'])and a['sec']>max(q[0]for q in ls)
    if check_remote:
        commit=check_remote
        assert re.fullmatch('[a-f0-9]{40}',commit)
        def git(*args):return subprocess.check_output(['git','-C',str(REPO),*args])
        git('merge-base','--is-ancestor',commit,'origin/habitable-zone')
        for p in [f,m]:
            proof=git('show',commit+':habitable-zone/ffi2/'+str(p))
            assert proof==p.read_bytes(),str(p)
    return v,r
if __name__=='__main__':
    i,j=map(int,sys.argv[1].split('.'));freeze(i,j,dry='--dry' in sys.argv)
