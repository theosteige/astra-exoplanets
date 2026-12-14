"""Seal the existing-data extension. This does not grant access to new archives."""
from tx_rank import *
def run():
    p=X/'lock.json'
    if p.exists():raise FileExistsError
    selected,items,subjects,visits=read(X/'primary.csv'),read(X/'objects.csv'),read(X/'stars.csv'),gzrows(X/'visits.csv.gz')
    assert (len(selected),len(items),len(subjects),len(visits))==(59,80,54,526)
    assert len({(r['tic'],r['sector'])for r in visits})==526
    ids={r['tic']for r in subjects}
    assert not ids&{r['tic']for r in read(X/'overlap.csv')}
    assert not ids&{r['tic']for r in read(V/'stars.csv')}
    assert not ids&{'175264879','175261852','178973368','178927572','178943458','68573783'}
    assert ids=={r['tic']for r in json.load(gzip.open(X/'fop_final.json.gz'))}
    assert json.load(open(X/'reports.json'))['queries']==len(ids)
    allowed={};blocked=set();evidence={}
    for path in ['split.csv','deeper/downloads.csv','late/downloads.csv','kbridge/tess.csv']:
        evidence[path]=sha(path)
        for r in read(path):
            key=r['tic'],r['sector']
            if r['role']in ['test','reserve','holdout']:blocked.add(key)
            if path!='kbridge/tess.csv'and (r['role'],r['discovery'],r['method'])==('discovery','True','2min'):allowed[key]=r['file']
    for r in visits:
        k=r['tic'],r['sector']
        assert k not in blocked and r['archive_url'].endswith('/'+allowed[k])
        assert r['cache']and not Path(r['cache']).is_absolute()
        assert r['origin']=='outer' or r['was_used']=='True'
    files=[Path(name)for name in ['tx_rank.py','tx_prepare.py','tx_public.py','tx_retry.py','tx_seal.py','tx_fit.py','tt_rank.py','tt_roster.py','tt_fetch.py','tt_curves.py','tt_fit.py','tt_scan.py','tt_reports.py','tt_public.py']]
    files.extend(X/f for f in ['overlap.csv','guard.json','rank.csv','primary.csv','stars.csv','objects.csv','visits.csv.gz','reject.csv','reports.json','fop.json.gz','fop_final.json.gz'])
    info=dict(utc=dt.datetime.now(dt.timezone.utc).isoformat(),policy='Exploratory residual timing screen on 526 already opened two-minute discovery exposures. Use original local array bytes only. No new external photometry, TESS sectors, K2 or Kepler time series, RVs, follow-up files or test exposures. No orbital or novelty claim from this roster. Any separate test requires a new sealed prediction.',inputs=evidence,files={str(f):sha(f)for f in files})
    p.write_text(json.dumps(info,sort_keys=True,indent=2)+'\n')
    print('hash',sha(p),'files',len(files)+1)
if __name__=='__main__':run()
