"""Freeze summaries, exposure boundaries, search and signed recovery diagnostics."""
from pathlib import Path
import json
from imaged_access import PLAN,RESULTS,SCOPE,PERMIT,verify,allocation,save,sha,urls,read,stamp,D
from imaged_allocate import ledger
from precision_freeze import dependencies
from imaged_kernel import synthetic


def files():
    codes=[Path('imaged_'+v+'.py')for v in ('inventory','guards','power','allocate','access','kernel','pipeline','freeze')]
    keep=dependencies(codes)|{Path('coherent.cpp')}
    for tag in ('','external','blocked'):
        keep.update(D/tag/x for x in ('sample.csv','split.json','inputs.csv'))
    keep.update(D/x for x in ('stellar.csv','stellar_context.json','tess_metadata.csv','tic_extension.json',
        'optics/excluded.csv','optics/source.json','optics/sample.csv','optics/receipts.csv',
        'host_inventory/census.csv.gz','host_inventory/summary.json'))
    keep.update(PLAN/x for x in ('audit.json','best.csv','campaigns.csv','candidates.csv.gz',
        'control_exposures.csv','controls.csv','controls.json','geometry.csv.gz','guards.csv.gz',
        'planets.csv.gz','power.csv','receipts.csv.gz','sample.csv','sectors.csv','PROTOCOL.md','selftest.json'))
    return sorted(keep)


def freeze():
    reg=PLAN/'registration.json'
    if reg.exists():
        h=json.loads((PLAN/'seal.json').read_bytes())['sha256']
        verify(h)
        return
    assert not PERMIT.exists() and not (RESULTS/'source.json').exists()
    ledger()
    tg,kg,cg=allocation()
    for td in (tg,cg):
        for k,row in td.items():urls(*k,row)
    ss=read(PLAN/'sample.csv')
    assert (ss.role=='primary').sum()==3 and (ss.role=='secondary').sum()==2
    assert (ss.prv*1.08<86.).all()
    assert len(read(PLAN/'controls.csv'))==9
    save(PLAN/'selftest.json',dict(mock=True,period=36.27213,results=synthetic()))
    m=dict(utc=stamp(),scope=SCOPE,code='imaged_pipeline.py',protocol='design/imaged/PROTOCOL.md',
           stars=len(kg),new_tess_visits=len(tg),old_control_visits=len(cg),old_control_hosts=5,
           reserved='All other observations including both C18 campaigns and the 19 explicitly withheld TESS visits.',
           separate_release='Independent verification and authorization required before any discovery access.',
           inputs={str(p):sha(p.read_bytes())for p in files()})
    save(reg,m)
    digest=sha(reg.read_bytes())
    save(PLAN/'seal.json',dict(file=str(reg),sha256=digest))
    verify(digest)


if __name__=='__main__':freeze()
