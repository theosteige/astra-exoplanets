"""Bind chronological roles to the prospective catalog independently of the search code."""
from geography import *
from collections import Counter
import gzip
def check():
    tab=pd.read_csv('roster.csv',dtype={'source_id':'int64'})
    visits=pd.read_csv('roles.csv.gz',dtype={'source_id':'int64'})
    assert not visits.duplicated(['source_id','sec']).any()
    assert tab.source_id.nunique()==len(tab)==6785
    assert set(tab.source_id)==set(visits.source_id)and np.array_equal(tab.survey_id,np.arange(1,len(tab)+1))
    v=visits.merge(tab[['source_id','survey_id','dn','hn','tars_ok']],on=['source_id','survey_id'],how='left')
    assert v.dn.notna().all()
    tr=v.role_code!='R';t=v.role_code=='T';d=v.role_code=='D'
    assert (tr==v.groupby('source_id').cumcount().lt(v.dn)).all()and np.all(v.groupby('source_id').sec.diff().fillna(1)>0)
    assert np.all(v[t].sec.between(56,96))and np.all(v[t].tars_ok)and np.all(v[d].sec.between(1,55))
    assert np.all(tab.dn>=2)and np.all(tab.hn>=2)
    assert int(d.sum())==26459 and int(t.sum())==3829
    assert int((~tr&(v.sec<=110)).sum())==27384 and (v.role_code.isin(['D','T','R'])).all()
    assert np.all(v.groupby('source_id').sec.max().to_numpy()<=112)
    assert set(tab.source_id).isdisjoint(read('metadata/geometry.json')['prior'])
    return dict(targets=len(tab),lanes=dict(Counter(tab.lane)),roles=dict(Counter(visits.role_code)),reserve_through_110=27384)
def main():
    assert not any(Path(p).exists()for p in ['discovery','reserve','forecasts','split.json','split.sha256'])
    totals=check()
    own='PLAN.md roster.csv roles.csv.gz geography.py choose.py k2check.py k2check.log seal.py metadata/geometry.json calibrate.log controls/comparison.csv calibrate.py tars_probe.py tars_controls.py'.split()
    j=dict(utc=utc(),scope='FFI2. Chronological prefixes by Gaia DR3 direction. D and T are discovery. R and every unlisted sector are closed until a remotely recorded forecast.',counts=totals,sha256={f:sha(f)for f in own})
    p=Path('split.json');p.write_text(json.dumps(j,indent=1)+'\n')
    Path('split.sha256').write_text(f'{sha(p)}  split.json\n')
    print(j['utc'],sha(p),totals)
if __name__=='__main__':main()
