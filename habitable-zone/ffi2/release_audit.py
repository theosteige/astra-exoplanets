"""Offline cross-check of the shipped observation and prediction ledgers."""
from acquisition import SPLIT,REMOTE,jobs,sha,read
from pathlib import Path
import pandas as pd
import gzip,json,math
def run():
    jobs()
    roster=pd.read_csv('roster.csv',dtype={'source_id':'int64'})
    roles=pd.read_csv('roles.csv.gz',dtype={'source_id':'int64'})
    audit=Path('tables')
    stars=pd.read_csv(audit/'directions.csv.gz',dtype={'source_id':'int64'})
    data=pd.read_csv(audit/'products.csv.gz',dtype={'source_id':'int64'})
    missed=pd.read_csv(audit/'missing.csv.gz',dtype={'source_id':'int64'})
    if len(stars)!=len(roster):raise ValueError('Discovery is unfinished')
    assert stars.principal_status.notna().all()
    assert len(stars)==stars.source_id.nunique()==roster.source_id.nunique()
    assert set(zip(stars.source_id,stars.survey_id))==set(zip(roster.source_id,roster.survey_id))
    labels=['survey_id','source_id','sec','role']
    discovery=roles[roles.role_code.isin(['D','T'])].rename(columns={'role_code':'role'})
    merged=pd.concat([data[labels],missed[labels]],ignore_index=True)
    assert not merged.duplicated(['source_id','sec']).any()
    assert sorted(merged.itertuples(index=False,name=None))==sorted(discovery[labels].itertuples(index=False,name=None))
    assert len(data)==stars.received.sum() and len(merged)==stars.planned.sum()
    assert (stars.started>read('split.json')['utc']).all()
    look=stars.set_index('source_id');rec=data.set_index(['source_id','sec'])
    assert (data.received>=data.requested).all()
    assert all(t.received<=look.loc[t.source_id,'complete']for t in data.itertuples())
    table=pd.read_csv(audit/'trials.csv',dtype={'source_id':'int64'})
    assert table.order.tolist()==list(range(1,len(table)+1))and len(table)<=20
    assert table.source_id.nunique()==len(table)
    assert set(stars.source_id[stars.forecast])==set(table.source_id)
    alt=pd.read_csv('alternate_visits.csv',dtype={'source_id':'int64'})
    assert not alt.duplicated(['source_id','sec']).any()
    for a in alt.itertuples():
        src=rec.loc[(a.source_id,a.sec)]
        assert src.role==a.role=='D' and a.primary==src.sha256
        assert look.loc[a.source_id,'complete']<=a.requested<=a.received
    priors=pd.read_csv('prior_ledger.csv',dtype={'source_id':'int64'})
    assert set(priors.loc[priors.attempted,'source_id'])==set(table.source_id)
    for row in priors.itertuples():
        p=Path('priority')/str(row.tic)
        assert sha(p/'exofop.json')==row.exofop_json
        assert sha(p/'local_text.json')==row.local_receipt
        assert row.community==0 and pd.isna(row.tag_keys)
        assert row.ps==row.toi==row.planet_parameters==row.tois==row.ctois==row.time_series==row.files==row.local_hits==0
        assert int(read(p/'scan.json')['g'])==row.source_id
    for v in table.itertuples():
        g=int(v.source_id);p=Path(f'forecasts/{g}.json');q=read(p)
        a=read(f'reserve/{g}_attempt.json');b=read(f'reserve/{g}_result.json')
        assert sha(p)==qhash(p)==v.forecast==a['digest']==b['forecast']
        assert q['split_commit']==REMOTE and q['guard_split']==SPLIT
        assert a['remote_verified']and v.commit==a['commit']==b['commit']
        assert q['ordinal']==v.order and q['source_id']==g and b['stats']['passed']==v.passed
        assert q['utc']==v.frozen and a['utc']==v.attempted and b['utc']==v.closed
        assert look.loc[g,'complete']<v.frozen<v.attempted<=v.first_request<=v.closed
        assert len(q['discovery'])==look.loc[g,'received']
        for x in q['discovery']:
            z=rec.loc[(g,x['sec'])]
            assert z.sha256==x['sha256'] and z.url==x['url'] and z.role==x['role']
        held=roles[(roles.source_id==g)&(roles.role_code=='R')]
        assert set(held.sec)==set(q['no_matching_geometry'])|{m['sec']for m in q['tests']}
        assert set(map(int,b['visits']))=={x['sec']for x in q['tests']}
        for z in b['visits'].values():
            assert z['requested']>=v.attempted and z['role']=='R' and z['forecast']==v.forecast
            assert z['sec'] in held.sec.values and z['sec']>max(y['sec']for y in q['discovery'])
        for file,value in q['hashes'].items():
            f=Path(file)
            if f.is_file():assert sha(f)==value,(file,value)
        assert q['opposite']['sign']==-1 and q['clock']['sign']==1
        assert q['ordinal']==v.order and q['survey_id']==v.survey_id
        assert b['source_id']==g and b['commit']==v.commit and b['utc']==v.closed
        assert q['tic']==b['tic']==v.tic and q['utc']==v.frozen and a['utc']==v.attempted
        assert abs(q['clock']['period']-v.period)<1.e-11 and v.radius_proxy<=2.5
        assert q['star']['p_venus']<=v.period<=q['star']['p_mars']
        assert v.first_request==min(m['requested']for m in b['visits'].values())
        assert all(m['received']<=v.closed for m in b['visits'].values())
        stats=b['stats']
        status=stats['complete'] and stats['point']['passed'] and stats['integrated']['passed'] and not stats['opposite']['passed']
        assert v.passed==stats['passed']==status and stats['complete']
        assert v.events==stats['point']['n'] and v.covered_sectors==stats['point']['nsec']
        for column,mode,key in [('fixed','point','adjusted'),('fixed_p','point','phase_p'),('marginal','integrated','adjusted'),('marginal_p','integrated','phase_p'),('brightening','opposite','adjusted')]:
            value=stats[mode].get(key)
            measured=getattr(v,column)
            assert (pd.isna(measured) if value is None else math.isclose(measured,value,abs_tol=1.e-11)),(v.tic,column,measured,value)
        s=read(f'priority/{v.tic}/scan.json')
        assert s['arxiv']['n']==s['datacite']['n']==s['zenodo']['n']==0
        if s['arxiv'].get('evidence'):
            docs=read(Path(f'priority/{v.tic}')/s['arxiv']['evidence'])
            assert [k['alias']for k in docs]==s['aliases']
            assert all(k['known_empty']and k['rows']==0 and k['proof'] for k in docs)
    print('AUDITED',len(stars),'directions',len(data),'available',len(missed),'missing',len(table),'closed trials',int(table.passed.sum()),'recoveries')
def qhash(path):return path.with_suffix('.sha256').read_text().split()[0]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    run()
