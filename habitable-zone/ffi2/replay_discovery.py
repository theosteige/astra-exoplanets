"""Reproduce the signed discovery search, regression and timing quadrature for a completed trial.
Use precomputed detector basis functions. Public target curves can be fetched afresh.
"""
from replay import compare
from protocol import *
from acquisition import parse_tglc,parse_tars,session,urls,hashed
from seal_forecast import H,V
import argparse
def rebuild(g,r,plan):
    arrays={};seen=set()
    for q in plan['discovery']:
        s,c,d,k=q['sec'],q['cam'],q['ccd'],q['role']
        assert s not in seen;seen.add(s)
        allowed=urls(g,s,c,d,plan['tic'],k)
        assert q['url']in allowed
        errors=[]
        for u in allowed:
            try:
                z=session().get(u,timeout=(8,40));z.raise_for_status();buf=z.content
                assert hashed(buf)==q['sha256']
                if k=='D':a,header=parse_tglc(buf,g,s,c,d,r)
                else:a,header=parse_tars(buf,g,s,c,d,plan['tic'],r.ra,r.dec)
                arrays[str(s)]=a
                print('DISCOVERY',g,k,s,q['sha256'],flush=True)
                break
            except Exception as er:errors.append(str(er))
        if str(s)not in arrays:raise RuntimeError((g,s,errors))
    return arrays
def verify(g,w,online=True):
    manifest=H/f'{g}.json';plan=read(manifest);meta=read(paths(g)[1])
    assert (V/f'{g}_result.json').is_file() and read(V/f'{g}_result.json')['forecast']==sha(manifest)
    assert sha(manifest)==manifest.with_suffix('.sha256').read_text().split()[0]
    assert sha(paths(g)[1])==plan['hashes'][str(paths(g)[1])]and meta['split']==plan['guard_split']==SPLIT
    assert plan['source_id']==g and meta['ids']==[plan['tic']]
    r,ls=w[g];checks=plan['hashes']
    for p in checks:
        if p.startswith('cameras/')or p in ['scan.py','diagnose.py','normalize.py','matched.cpp','profile_kernel.cpp','acquisition.py','clocks.py']:
            assert sha(p)==checks[p],p
    for q in plan['discovery']:
        k=q['sec'],q['cam'],q['ccd'],q['role']
        assert k in ls and meta['sectors'][str(q['sec'])]['sha256']==q['sha256']
    if online:arr=rebuild(g,r,plan)
    else:
        assert sha(paths(g)[0])==meta['npz_sha256']
        with np.load(paths(g)[0])as f:arr={k:v for k,v in f.items()}
    assert set(arr)==set(meta['sectors'])
    curves=[]
    for k in sorted(arr,key=int):
        s=meta['sectors'][k];q=build(g,arr[k],int(k),s['cam'],s['ccd'])
        if q:curves.append(q)
    peaks=scored(r,curves)
    pf=Path(plan.get('selection',{}).get('table',f'checks/{g}.json.gz'))
    assert pf.as_posix() in (f'checks/{g}.json.gz',f'tier_checks/{g}.json.gz',f'proposal_checks/{g}.json.gz')
    assert sha(pf)==checks[pf.as_posix()]
    check=read_training(pf)['tests'][plan['trial_index']]
    ref=check['seed']
    primary=peaks
    if plan.get('selection',{}).get('level')=='cross':
        from cross_scan import matched
        p=Path(plan['selection']['cross_table'])
        assert p.as_posix()==f'cross_checks/{g}.json.gz'and sha(p)==checks[p.as_posix()]
        for path,h in checks.items():
            if path.startswith('cross_basis/')or path in ('cross_scan.py','cross_basis.py','detector.py'):assert sha(path)==h
        projected,records=matched(r,curves);peaks=scored(r,projected,cap_extra=30)
        table=read_training(p)
        compare(table['projection'],records,'projection')
        compare(table['peaks'],peaks,'projection.peaks')
    same=next((p for p in peaks if p['sign']==1 and abs(p['period']-ref['period'])<2.e-7 and abs(p['epoch']-ref['epoch'])<2.e-7 and p['duration']==ref['duration']),None)
    if not same:raise ValueError('Discovery pair was not recovered on this platform')
    compare(ref,same,'discovery.seed')
    opposite=max((p for p in primary if p['sign']==-1),key=lambda x:x['rank'])
    compare(plan['opposite'],dict(sign=-1,epoch=opposite['epoch'],period=opposite['period'],dur=opposite['duration'],rank=opposite['rank']),'discovery.bright')
    refined=summary(r,curves,same)
    print('REFINED',g,'P',refined['period'],'epoch',refined['epoch'],'duration',refined['dur'],'adjusted',refined['adjusted'],'radius proxy',refined['rp'],flush=True)
    # L-BFGS-B may converge to slightly different values on another architecture.
    for key,atol in [('epoch',2.e-4),('period',1.e-5),('dur',.006),('adjusted',.025)]:
        assert abs(check[key]-refined[key])<=atol,(g,key,check[key],refined[key])
    # Always use the locked parameters for any propagation or test.
    model=plan['clock']
    h,_=distribution(data_for(curves),model['epoch'],model['period'],model['dur'],r.rad)
    compare(model,h,'timing')
    pred=predictions(h,2500.,4640.)
    compare(plan['timings'],pred,'predictions')
    print('DISCOVERY REPRODUCED',plan['ordinal'],g,plan['tic'],len(curves),len(pred),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source',nargs='*',type=int);p.add_argument('--cached',action='store_true')
    args=p.parse_args()
    ids=args.source or [int(f.stem.split('_')[0])for f in sorted(V.glob('*_result.json'))]
    if not ids:raise SystemExit('No completed trials')
    w=jobs()
    for g in ids:verify(g,w,online=not args.cached)
