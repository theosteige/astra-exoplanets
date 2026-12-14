"""Timing visit allocation by public orbit and static coverage. No time series."""
from gi_meta import *
import datetime as dt
# Values give the number of latest nominal transit epochs to withhold.
# All channels for the corresponding sectors must remain closed.
PICKS={
'167573692':('flagged',2),'441765914':('explore',0),'382200986':('explore',1),
'309792357':('positive',3),'1551345500':('flagged',7),'232608943':('explore',0),
'172370679':('explore',1),'458481611':('explore',0),'349972412':('positive',0),
'207425167':('prior_ttv',0),'149601126':('positive',4),'198161914':('explore',2),
'142381532':('flagged',0),'391904697':('explore',0),'259274960':('explore',5)}
def sign(p):
    return str(p.relative_to(H)) if p.is_absolute() and p.is_relative_to(H)else str(p)
def clean(p):
    f=gzip.open if str(p).endswith('.gz')else open
    with f(p,'rt')as h:
        for q in csv.DictReader(h):yield q
def project_prior(stars):
    h={}
    history=defaultdict(list)
    for z in ['search_cohorts.csv','search_cohorts_5336.csv','visits.csv','visits_catalog.csv','sparse_clean.csv','ranked.csv','events_unmatched.csv','prior_ranked_0_122.csv','prior_tce.csv']:
        p=H/'results'/z;h[sign(p)]=sha(p)
        for row in clean(p):
            t=row.get('tic')
            if t in stars:
                history[t].append(dict(tic=t,source=z,identifier=row.get('key',''),period=row.get('period',''),sign=row.get('sign',''),group=row.get('group',''),label=row.get('label',''),batch=row.get('batch',''),sectors=row.get('n',''),first=row.get('secmin',''),last=row.get('secmax','')))
    for z in ['../survey/prior_visits.csv','../survey/visits.csv.gz','../survey/hybrid/visits.csv.gz','../diagnostics/m9try.csv','split.csv','late/downloads.csv','kbridge/tess.csv','deeper/downloads.csv']:
        p=Path(z);h[sign(p)]=sha(p)
        assert not any(str(x.get('tic'))in stars for x in clean(p)),p
    m=Path('../diagnostics/m9ids.txt');h[str(m)]=sha(m)
    sample=set(m.read_text().split())
    assert len(sample)==35 and not sample&stars.keys()
    r={q['tic']:q for q in clean('../survey/stars.csv')if q['tic']in sample}
    assert set(r)==sample
    guard=[(x['ra16'],x['dec16'])for x in r.values()]
    precise=read('../k2/design/precision/sample.csv');assert len(precise)==219
    loc=positions([(q['ra'],q['dec'])for q in stars.values()])
    for k,vals in [('m9',guard),('precision',[(q['ra'],q['dec'])for q in precise])]:
        q=cKDTree(positions(vals));sep,_=q.query(loc);arc=2.*np.rad2deg(np.arcsin(sep/2.))*3600.
        assert min(arc)>300.
        h[k+'_nearest_arcsec']=round(min(arc),4)
        for u,row in enumerate(stars.values()):row[k+'_arcsec']=round(arc[u],4)
    h['older_archives']=json.loads((G/'guards.json').read_bytes())
    for p in [H/'results/host_inventory.csv',H/'ref/exo_toi.dat',H/'ref/nasa_toi.dat',H/'results/ps_compact.csv',H/'ref/exo_ctoi.dat']:h[sign(p)]=sha(p)
    write(G/'triggers.csv',[q for t,vs in history.items()for q in vs]);(G/'joins.json').write_text(json.dumps(h,indent=2,sort_keys=True)+'\n')
    return history
def history_lookup(stars,prior):
    rows=read(G/'visits.csv')
    by=defaultdict(list);op=[]
    for r in rows:
        t=r['tic']
        if t in stars:by[t].append(r)
    for t,vs in by.items():
        hist=next((x for x in prior[t]if x['source']=='search_cohorts.csv'),None)
        if hist:
            assert int(hist['sectors'])==len(vs)
            assert min(int(z['sector'])for z in vs)==int(hist['first'])
            assert max(int(z['sector'])for z in vs)==int(hist['last'])
        if prior[t]:assert PICKS[t][1]==0 and hist
        qlp={str(int(f.stem.split('s')[-1]))for f in (H/'data/sparse'/t).glob('qlp-s*.fits')}
        if qlp:assert hist
        for s in sorted(qlp,key=int):
            op.append(dict(tic=t,sector=s,origin='historical_qlp',evidence='fits_present',where='data/sparse/'+t+'/qlp-s'+s.zfill(4)+'.fits',archive_sha256='',extraction_sha256=''))
        for r in vs:
            s=r['sector'];loc=H/'data/lc'/t/(s.zfill(3)+'.npz');m=loc.with_suffix('.json')
            msha=es='';cache='';seen=''
            if m.is_file():
                q=json.loads(m.read_bytes());assert str(q['TICID'])==t and str(q['SECTOR'])==s and q['archive_url'].endswith('/'+r['file'])
                msha=q['archive_sha256'];es=q['extracted_sha256'];seen='archived_header'
                if loc.is_file():cache=str(loc.relative_to(H));seen='archive_and_extraction'
            if hist and not seen:seen='cohort_census'
            assert not loc.exists()or seen=='archive_and_extraction'
            if seen:
                assert PICKS[t][1]==0
                op.append(dict(tic=t,sector=s,origin='historical_spoc',evidence=seen,where=cache,archive_sha256=msha,extraction_sha256=es))
            pieces='/'.join(t.zfill(16)[k:k+4]for k in [0,4,8,12])
            url=f'https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s.zfill(4)}/{pieces}/'+r['file']
            start=dt.datetime.strptime(r['file'][4:17],'%Y%j%H%M%S').replace(tzinfo=dt.timezone.utc).timestamp()/86400.+2440587.5
            r.update(start=start,prior=seen or 'none',archive_sha256=msha,extracted_sha256=es,cache=cache,origin='previous'if cache else 'archive',archive_url=url)
    write(G/'previous.csv',op);return by
def allocate(stars,by):
    v=[];clocks=[]
    objects=read(G/'objects.csv')
    for t,star in stars.items():
        allc=[z for z in objects if z['tic']==t];prime=next(z for z in allc if z['name']==star['name'])
        ordered=[prime]+[x for x in allc if x!=prime]
        role,nres=PICKS[t];timing=[]
        for r in ordered:
            lead=r==prime or r['name']in ['TOI-2525 b','TOI-1812.02','TOI-4504 d']
            window=5. if t=='349972412'else 2. if t=='149601126'else .65
            obj=dict(id=f'GI{len(clocks):03}',status=role if lead else'context',primary=int(lead),days=window,**r);clocks.append(obj)
            if lead:timing.append(obj)
        near=[];nom=[]
        for visit in by[t]:
            sec=visit['sector'];a=visit['start']
            guesses=[]
            for obj in timing:
                p,e,h=[float(obj[k])for k in ['period','epoch_bjd','hours']]
                for n in range(math.ceil((a-obj['days']-e)/p),math.floor((a+28.9+obj['days']-e)/p)+1):
                    when=e+n*p;guesses.append((obj['id'],n,when))
                    if obj==timing[0]and a+.5<=when<=a+26.:nom.append((when,sec))
            near.append((visit,guesses))
        pile=set(k for _,k in sorted(nom)[-nres:])if nres else set()
        assert not nres or len(pile)==nres
        reserve_epochs={(i,n)for z,gs in near if z['sector']in pile for i,n,when in gs}
        for visit,gs in near:
            withheld=visit['sector']in pile or any((i,n)in reserve_epochs for i,n,b in gs)
            usage='reserve'if withheld else'discovery'if gs else 'outside_window'
            assert not withheld or visit['prior']=='none'
            v.append(dict(**visit,role=usage,status=role,clocks=' '.join(f'{i}[{n}]={b:.9f}'for i,n,b in gs)))
        star.update(status=role,nominal_reserve=nres,assigned=' '.join(z['sector']for z in v if z['tic']==t and z['role']=='discovery'),reserved=' '.join(z['sector']for z in v if z['tic']==t and z['role']=='reserve'))
    assert len(v)==len({(x['tic'],x['sector'])for x in v})
    write(G/'allocation.csv',v);write(G/'clocks.csv',clocks)
    print('assigned',Counter(q['role']for q in v),'clocks',len(clocks),'mining',len(stars))
    return v
def decorate(stars,h):
    fop=json.loads((G/'metadata.json').read_bytes());b=json.loads((G/'binary.json').read_bytes());d4=json.loads((G/'dr4.json').read_bytes())
    hits=json.loads((G/'reports.json').read_bytes())['hits'];ef=read(H/'ref/exo_toi.dat')
    for t,r in stars.items():
        assert int(r['prior'])==0 and num(r['darc'])>300.
        m=fop[t]
        r.update(n_trigger=len([v for v in h[t]if v['source']not in ['search_cohorts.csv','search_cohorts_5336.csv']]),fop_flags=' '.join(k for k,v in m['flags'].items()if v),fop_p=' '.join(str(x['per'])for x in m['planet_parameters']),public_refs=sum(x['tic']==t for x in hits),catalog_comments=' | '.join(x['Comments']for x in ef if x['TIC ID']==t and x['Comments']),villanova='listed'if b[t].get('match')else'no_exact_match'if b[t].get('ok')else'unavailable')
        for k in [3,4]:
            src=b['gaiadr3.gaia_source']if k==3 else d4
            z=next(x for x in src['rows']if x['source_id']==src['ids'][t])
            r[f'dr{k}']=z['source_id'];r[f'ruwe{k}']=z['ruwe'];r[f'multi{k}']=z['ipd_frac_multi_peak']
            for flag in ['vari_eclipsing_binary','nss_two_body_orbit']:
                r[f'{flag}{k}']=sum(x['source_id']==src['ids'][t]for x in b[f'gaiadr{k}.'+flag]['rows'])
        print(t,r['name'],r['status'],r['villanova'],r['n_trigger'],len(r['assigned'].split()),r['reserved'])
    write(G/'stars.csv',list(stars.values()))
def run():
    if (G/'allocation.json').exists():raise FileExistsError
    stars={}
    for q in read(G/'census.csv'):
        t=q['tic']
        if q['interest']=='1'and t in PICKS:stars.setdefault(t,q)
    assert len(stars)==len(PICKS)
    h=project_prior(stars);by=history_lookup(stars,h);allocate(stars,by);decorate(stars,h)
if __name__=='__main__':run()
