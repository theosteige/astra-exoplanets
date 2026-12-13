"""Seal a metadata-only, target-by-target CHEOPS and TESS allocation."""
from ch_inventory import C,D,read,digest,now,catalog
import collections,json,itertools,re
from pathlib import Path
def check():
    visits=list(read(C/'visits.csv'));tess=list(read(C/'tess.csv'))
    products=list(read(C/'products.csv'));stars=list(read(C/'hosts.csv'))
    assert len(stars)==99 and len({r['tic']for r in stars})==99
    assert len(visits)==len({r['file_key']for r in visits})==len({r['visit_id']for r in visits})==955
    assert len({r['file_key'].rsplit('_V',1)[0]for r in visits})==955
    assert len(tess)==len({(r['tic'],r['sector'])for r in tess})==461
    assert not any(r['role']=='reserve'and(r['history']or r['legacy']=='discovery')for r in tess)
    assert not any(r['role']=='discovery'and r['legacy']=='test'for r in tess)
    for s in stars:
        v=[x for x in visits if x['tic']==s['tic']]
        for a,b in itertools.combinations(v,2):
            if a['role']==b['role']:continue
            assert a['visit_group']!=b['visit_group']
            assert max(float(a['bjd_start']),float(b['bjd_start']))-min(float(a['bjd_end']),float(b['bjd_end']))>.55
    assert len(products)==1910 and len({p['product']for p in products})==1910
    assert {(p['file_key'],p['tic'],p['visit_id'],p['aperture'])for p in products}=={(r['file_key'],r['tic'],r['visit_id'],ap)for ap in ['default','rinf']for r in visits}
    assert all(re.fullmatch(r'CH_PR\d+_TG\d+_V\d+',r['file_key']) for r in visits)
    assert '175261852'not in {r['tic']for r in visits+tess}
    return json.loads((C/'plan.json').read_text())['counts']
def main():
    lock=C/'allocation.json'
    if lock.exists():raise FileExistsError(lock)
    counts=check()
    names=['ch_inventory.py','ch_plan.py','ch_products.py','ch_seal.py','kb_split.py','kb_inventory.py','kb_cheops.py','overlap.py',D/'cheops_visits.json.gz',D/'cheops_source.json',*sorted(C.glob('*.csv')),*(C/name for name in ['plan.json','source.json','browse.json','epic212609826_coverage.json'])]
    plan=dict(utc=now(),counts=counts,files={str(p):digest(p) for p in names},
        study='Additional temperate transit signals on catalogued cool hosts.',
        stage='Allocation only. No CHEOPS light curves in this arm retrieved or viewed before this seal.',
        policy=['Allowed discovery exposures are the exact discovery rows in visits.csv and tess.csv. Every extraction and processing version of a visit shares its role.',
        'Do not retrieve any reserved CHEOPS measurements, TESS data at any cadence in a reserved sector on that host, or unused independent observations before a separate frozen prediction manifest and timestamp.',
        'Overlapping CHEOPS exposure ranges and groups separated by <=0.55 days on the same target stay together. Legacy data and all discovery re-uses count only as discovery.',
        'Use known planets and brightening controls, test timing in BJD TDB, preserve all failed tests and disclose multiple searches. Repeated processing of a visit is not independent.'])
    lock.write_text(json.dumps(plan,indent=2,sort_keys=True)+'\n')
    print(digest(lock),len(names),counts)
if __name__=='__main__':main()
