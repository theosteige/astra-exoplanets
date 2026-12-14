"""Select the discovery-only timing sample and project its access credentials."""
from tt_rank import *
def gzrows(p):
    with gzip.open(p,'rt')as f:return list(csv.DictReader(f))
def roster():
    if (V/'lock.json').exists():raise FileExistsError('allocation exists')
    hist=json.loads(Path('split.sha256.json').read_bytes())
    for f in ['target_list.csv','split.csv','stars.csv','catalog.csv','sectors.csv']:
        if hist[f]!=sha(f):raise ValueError('unknown allocation')
    ranked=read(V/'rank.csv')
    chosen=[q for q in ranked if (float(q['per_transit'])>=3. and float(q['expected_count'])>=5.)or q['timing_control']=='1']
    keys={(q['tic'],q['name'])for q in chosen}
    ids={t for t,n in keys};assert len(ids)==73 and len(chosen)==len(keys)==78
    stars=[r for r in read('target_list.csv')if r['tic']in ids]
    others=[r for r in read(V/'bodies.csv')if r['tic']in ids]
    assert len(stars)==73 and len(others)==110
    prim={(r['tic'],r['name']):i for i,r in enumerate(chosen)}
    bodies=sorted(others,key=lambda r:(int(r['tic']),float(r['period'])))
    labels=[]
    for i,r in enumerate(bodies):
        k=r['tic'],r['name']
        status='control'if r['name']in ['TOI-270 c','TOI-270 d','LP 791-18 c','TOI-1266 b','TOI-1266 c','TOI-700 c','TOI-700 d']else 'explore'if k in prim else 'context'
        labels.append(dict(id=f'TT{i:03}',status=status,primary=int(k in prim),**r))
    ss={(v['tic'],v['sector']):v for v in read('split.csv')}
    files=[r for r in gzrows(V/'available.csv.gz')if r['tic']in ids];seen=set()
    for r in files:
        k=r['tic'],r['sector'];x=ss[k]
        assert k not in seen and x['role']=='discovery'and x['discovery']=='True'and x['method']=='2min'
        assert r['archive_url'].startswith('https://stpubdata.s3.amazonaws.com/tess/public/tid/')and r['archive_url'].endswith('/'+x['file'])
        assert r['origin']=='outer' or x['was_used']=='True'
        if r['cache']:
            assert not Path(r['cache']).is_absolute() and '..'not in Path(r['cache']).parts
        else:assert r['origin']=='previous' and x['was_used']=='True'
        r.update(was_used=x['was_used'],role=x['role'],method=x['method']);seen.add(k)
    assert len(files)==1051 and sum(not r['cache']for r in files)==511
    write(V/'stars.csv',stars);write(V/'primary.csv',chosen);write(V/'objects.csv',labels);write(V/'visits.csv.gz',files)
    write(V/'positions.csv',[dict(tic=r['tic'],ra=r['ra'],dec=r['dec'],name=r['name'])for r in stars])
    prov={name:sha(p)for name,p in [('split.sha256.json',Path('split.sha256.json')),('split.csv',Path('split.csv')),('target_list.csv',Path('target_list.csv')),('ps_compact.csv',H/'results/ps_compact.csv'),('nasa_toi.dat',H/'ref/nasa_toi.dat')]}
    (V/'history.json').write_text(json.dumps(prov,indent=2,sort_keys=True)+'\n')
    print('subjects',Counter(x['status']for x in labels),'sources',Counter((x['origin'],bool(x['cache']))for x in files))
if __name__=='__main__':roster()
