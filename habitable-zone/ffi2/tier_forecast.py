"""Bind the prespecified later-sector score to a deeper discovery-only selection.
Both levels of the signed search are separately hashed. Nothing is re-indexed.
"""
from pathlib import Path
import sys
from diagnose import jobs,saved,sha
import seal_forecast as primary
from tier import category
from tier_run import load_more
standard_plan=primary.plan

def unique_copy(source,dest):
    assert source.is_file(),source
    dest.parent.mkdir(exist_ok=True)
    if not dest.exists():
        with dest.open('xb')as f:f.write(source.read_bytes())
    assert sha(dest)==sha(source)

def extended_plan(idx,ii):
    roster=jobs();g=list(roster)[idx-1];r,ls=roster[g]
    assert not any(primary.V.glob(f'{g}*')) and not(primary.H/f'{g}.json').exists()
    group=category(r)
    q=saved(g,'tier_checks')
    assert q['class']==group and group
    a=q['tests'][ii]
    assert a['sign']==1 and a['period']>0
    tier_checks=Path(f'tier_checks/{g}.json.gz')
    name=f'{g}_{ii}.json.gz'
    ext=Path('tier_excursions')/name
    refs=sorted(Path('.').glob('tier_detector_*/'+name))
    assert len(refs)==1
    ref=refs[0]
    unique_copy(ext,Path('excursions')/name)
    unique_copy(ref,Path(str(ref)[5:]))
    assert len(list(Path('.').glob('detector_*/'+name)))==1
    try:
        primary.saved=load_more
        v=standard_plan(idx,ii)
    finally:
        primary.saved=saved
    for f in [tier_checks,ext,ref,*map(Path,['tier.py','tier_review.py','tier_run.py','tier_forecast.py'])]:
        v['hashes'][f.as_posix()]=sha(f)
    v['selection']=dict(level='extended',category=group,table=tier_checks.as_posix(),index=ii,
       principal=f'checks/{g}.json.gz',notes='Deeper discovery-only pass over the same D and T inputs with the same two signs. Test rule and trial budget unchanged.')
    assert v['clock']['period']==a['period']
    return v
if __name__=='__main__':
    idx,ii=map(int,sys.argv[1].split('.'))
    primary.plan=extended_plan
    primary.freeze(idx,ii,dry='--dry' in sys.argv)
