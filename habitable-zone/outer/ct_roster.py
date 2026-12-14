"""Project historical coverage into the CT timing allocation, preserving withheld visits."""
from ct_meta import *
def project_inputs():
    if (T/'allocation.json').is_file():raise FileExistsError
    src=T/'visits.csv.gz';v=gzrows(src);star={z['tic']for z in read(T/'stars.csv')}
    assert len(v)==164 and len(star)==31
    assert set(x['tic']for x in v)==star
    controls=[x for x in gzrows('ttv/visits.csv.gz')if x['tic']=='259377017']
    known=json.loads(Path('ttv/lock.json').read_bytes())
    for p in ['ttv/visits.csv.gz','ttv/objects.csv']:
        if sha(p)!=known['files'][p]:raise ValueError(p)
    assert len(controls)==7 and all(w['cache']and w['origin']=='previous'and w['role']=='discovery'for w in controls)
    for q in controls:q['start']=''
    allowed=v+controls
    # The public clock shape serves as a positive-control check only.
    c=[x for x in read('ttv/objects.csv')if x['tic']=='259377017']
    for z in c:z.update(reported_depth=z['depth_ppm'],reported_hours=z['hours'],depth_basis='catalog',claims='Retrospective control from the original TT1 discovery set')
    assert len(c)==3
    write(T/'allvis.csv.gz',allowed);write(T/'clocks.csv',read(T/'objects.csv')+c)
    closed=[];hist=[]
    for p in ['split.csv','deeper/downloads.csv','late/downloads.csv','kbridge/tess.csv']:
        for x in read(p):
            if x['tic']not in star and x['tic']!='259377017':continue
            y=dict(source=p,tic=x['tic'],sector=x['sector'],role=x['role'],method=x['method'],discovery=x.get('discovery',''))
            if y['role']in ['reserve','test','holdout']:closed.append(y)
            hist.append(y)
    write(T/'history.csv',hist)
    keep={(q['tic'],q['sector'])for q in allowed};deny={(q['tic'],q['sector'])for q in closed}
    if keep&deny:raise ValueError(keep&deny)
    assert len(keep)==171
    for r in allowed:
        if not any((q['tic'],q['sector'])==(r['tic'],r['sector'])and q['discovery']=='True'and q['role']=='discovery'and q['method']=='2min'for q in hist):raise ValueError((r['tic'],r['sector']))
    ids=star|{'259377017'}
    refs={}
    for p in [H/'ref/nasa_toi.dat',H/'results/ps_compact.csv',H/'results/search_cohorts.csv',H/'results/search_cohorts_5336.csv',H/'results/visits_catalog.csv',H/'results/visits.csv',H/'results/sparse_clean.csv']:
        data=read(p)
        refs[p.name]=dict(sha256=sha(p),hits=[{k:q.get(k)for k in ('tic','tid','toi','period','sign','epoch','batch','label','tfopwg_disp','pl_name','pl_orbper','pl_tranmid')if k in q}for q in data if q.get('tic',q.get('tid'))in ids])
    (T/'historical.json').write_text(json.dumps(refs,indent=2,sort_keys=True)+'\n')
    print('secure',len(keep),'deny',len(deny),'history',len(hist),'direct overlaps',len(keep&deny))
if __name__=='__main__':project_inputs()
