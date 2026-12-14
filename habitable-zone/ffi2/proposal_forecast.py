"""Lock a two-fold proposal after its separate baseline signed fit, preserving both passes."""
import seal_forecast as standard
from tier_forecast import unique_copy
from proposal import *
from cross_scan import bank,descriptor
normal_plan=standard.plan

def projected(idx,ii):
    w=jobs();g=list(w)[idx-1];r,steps=w[g]
    assert not any(standard.V.glob(f'{g}*')) and not (standard.H/f'{g}.json').exists()
    base=load_proposal(g,'checks');cross=saved(g,'cross_checks')
    k=base['cross_index'][ii]
    chosen=base['tests'][ii]
    assert chosen['seed']==cross['tests'][k]['seed'] and chosen['sign']==1
    assert not any(s in ('R','H')for _,_,_,s in steps)
    name=f'{g}_{ii}.json.gz';extra=Path('proposal_excursions')/name
    only=list(Path('.').glob('proposal_detector_*/'+name))
    assert len(only)==1
    ref=only[0]
    unique_copy(extra,Path('excursions')/name)
    unique_copy(ref,Path(str(ref)[len('proposal_'):]))
    assert len(list(Path('.').glob('detector_*/'+name)))==1
    try:
        standard.saved=load_proposal
        record=normal_plan(idx,ii)
    finally:
        standard.saved=saved
    more=[extra,ref,Path(f'proposal_checks/{g}.json.gz'),Path(f'cross_checks/{g}.json.gz'),CROSS/'manifest.json']
    more.extend(map(Path,['cross_basis.py','cross_scan.py','cross_controls.log','proposal.py','proposal_review.py','proposal_run.py','proposal_forecast.py','tier_forecast.py','tier.py','tier_run.py']))
    for obj in cross['projection']:
        b=obj['bank'];s,c,part=map(int,b.split('_'))
        assert (s,c)in [(u,v)for u,v,_,_ in steps]and part==side(g)
        assert all(side(y)!=part for y in bank(b)['ids'])
        f=CROSS/(b+'.npz')
        assert descriptor()[b]['sha256']==sha(f)
        more.append(f)
    for f in more:record['hashes'][str(f)]=sha(f)
    record['selection']=dict(level='cross',table=f'proposal_checks/{g}.json.gz',cross_table=f'cross_checks/{g}.json.gz',index=ii,cross_index=k,principal=f'checks/{g}.json.gz',
        notes='Two-fold camera projection generates the seed. The original data reduction supplies every refit and predictive time. The signed rival is the strongest brightening in the original reduction. Both signed discovery tables retained.')
    return record
if __name__=='__main__':
    idx,ii=map(int,sys.argv[1].split('.'))
    standard.plan=projected
    standard.freeze(idx,ii,dry='--dry'in sys.argv)
