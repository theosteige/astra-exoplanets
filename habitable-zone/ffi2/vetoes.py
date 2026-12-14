"""Export exploratory detector checks and same-exposure pixel fits. These rows overlap."""
from diagnose import *
import gzip
from collections import Counter
def readq(f):
    with gzip.open(f,'rt') as z:return json.load(z)
def audit():
    w=jobs();output=[];stats=Counter()
    for code in ['', 'tier_', 'cross_', 'proposal_']:
        for f in sorted(Path('.').glob(code+'detector_*/*.json.gz')):
            test=readq(f);g=test['g'];i=test['trial'];r,ls=w[g]
            p=Path(f'{code}checks/{g}.json.gz')
            arr=readq(p)['tests'] if p.exists()else []
            if i>=len(arr)or arr[i]['period']!=test['period']:
                assert not code and any((Path(pref+str(f)).exists() and sha(Path(pref+str(f)))==sha(f))for pref in ['tier_','proposal_']), f
                stats['copy_under_main']+=1;continue
            a=arr[i];events=np.array(a['events'])
            assert len(events)==len(test['events'])
            bad=set(test['shared'])
            other=Path(code+'excursions')/f.name
            flare=set();nflare=None
            if other.exists():
                q=readq(other);assert q['period']==a['period'] and q['sign']==a['sign']
                flare={z['cycle']for z in q['events']if z['veto']};nflare=len(flare)
            clip=events[~np.isin(events[:,1],list(bad|flare))]
            final=total(clip)
            record=dict(survey_id=r.survey_id,source_id=g,tic=test['tic'],period=a['period'],sign=a['sign'],
                reduction=code.rstrip('_') or 'primary',index=i,detector_limit=int(f.parent.name.split('_')[-1]),
                proxy_radius=a['rp'],S_earth=a['flux'],adjusted=a['adjusted'],n=len(events),nshared=len(bad),nexcursion=nflare,
                left=final['n'],unscaled_z=final.get('z'),unscaled_drop=final.get('drop'),when=test['utc'])
            sc=Path('scenes')/f.name
            if sc.exists():
                t=readq(sc);u=t['results']
                if t['clock']['period']==test['period']:
                    v=u['best'];target=u['target']['z']
                    record.update(target_prf_z=target,peak_prf_z=v['z'],east_arcsec=v['east'],north_arcsec=v['north'],
                                  delta_chi2=v['z']**2-target**2,deblended=t['photometry'].get('adjusted'))
                    stats['scene']+=1
            stats['with_shared']+=int(bool(bad))
            stats['with_opposite']+=int(bool(flare))
            stats['combined']+=int(bool(bad|flare))
            output.append(record)
    df=pd.DataFrame(output).sort_values(['survey_id','period','reduction','detector_limit'])
    df.to_csv('detector_rejections.csv',index=False)
    print('Camera checks',len(df),'directions',df.source_id.nunique(),dict(stats),'by screen',df.reduction.value_counts().to_dict())
    print('Sign totals',df.sign.value_counts().to_dict())
if __name__=='__main__':audit()
