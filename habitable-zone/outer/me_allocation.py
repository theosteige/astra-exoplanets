"""Review metadata, register disjoint MEarth products and forbid any TESS access at discovery."""
from me_plan import *
from me_fetch import write as emit,stamp
from pathlib import Path
import zipfile
CAL={'00445930-1516166':'92226327','22415815-6910089':'410153553'}
def association(rows,r):
    opts=[v for v in rows if v['tm']==r['tm']]
    if not opts:return None
    opts.sort(key=lambda v:(v['sameDR2']!='True',float(v['sep'])))
    if len(opts)>1 and (opts[0]['sameDR2']==opts[1]['sameDR2']):return None
    if float(opts[0]['sep'])>8.+.03*math.hypot(float(r['pmra']),float(r['pmdec'])):return None
    return opts[0]['tic']
def records():
    q=catread('qualified.csv.gz');used=cache();ids=catread('tic.csv.gz')
    c=H/'data/index/coordinates.parquet'
    old=pd.read_parquet(c,columns=['tic','ra','dec'],engine='pyarrow',filters=[('tic','in',sorted(used))]).drop_duplicates('tic')
    old=old[np.isfinite(old.ra+old.dec)];tree=cKDTree(xyz(old.ra.to_numpy(),old.dec.to_numpy()))
    kept=[];drops=[];updated=[]
    for r in q:
        tm=r['tm'];tid=r['tic']or association(ids,r)
        if not tid:drops.append(dict(tm=tm,reason='missing or ambiguous TIC'));continue
        if int(tid)in used:drops.append(dict(tm=tm,reason='historical TIC exposure'));continue
        closest,j=tree.query(xyz(float(r['ra']),float(r['dec'])));arc=float(closest[0]*206264.806)
        if arc<300.+.03*math.hypot(float(r['pmra']),float(r['pmdec'])):drops.append(dict(tm=tm,reason='historical near exposure'));continue
        if not r['tic']:updated.append((r['tm'],tid))
        r['tic']=tid;r['old_sep_all']=arc;r['role']='discovery';kept.append(r)
    print('extra ID matches',len(updated),'dropped',len(drops),Counter(x['reason']for x in drops),flush=True)
    assert len(set(r['tic']for r in kept))==len(kept)
    active=[{**r,**{n:float(r[n])for n in ['ra','dec','pmra','pmdec']}}for r in kept]
    assert len(match(active,'../k2/design/nearby/sample.csv',300.))==0
    offsets=[]
    for i,r in enumerate(kept):
        for q in kept[:i]:
            d=sep(float(q['ra']),float(q['dec']),float(r['ra']),float(r['dec']))
            if d<300.+.03*(math.hypot(float(q['pmra']),float(q['pmdec']))+math.hypot(float(r['pmra']),float(r['pmdec']))):
                offsets.append(dict(first=r['tic'],second=q['tic'],separation=d))
    emit('component_pairs.csv',offsets,cols=['first','second','separation'])
    emit('drops.csv',drops,cols=['tm','reason']);emit('stars.csv.gz',kept)
    ep=[];maint={r['tic']:r['tm']for r in kept};maint.update({v:k for k,v in CAL.items()})
    for r in read(H/'results/ps_compact.csv'):
        if r['tic']in maint:
            ep.append(dict(tm=maint[r['tic']],**{k:r.get(k,'')for k in ['tic','pl_name','tran_flag','pl_orbper','pl_tranmid','pl_trandur','pl_rade','depth','st_rad','st_mass','st_teff']}))
    assert {r['pl_name']for r in ep if r['tran_flag']=='1'}=={'LHS 1140 b','LHS 1140 c','LHS 3844 b'}
    emit('planets.csv',ep);files0=files();links=[]
    for r in files0:
        tm=r['tm']
        if tm not in maint.values():continue
        tag=Path(r['url']).stem
        if not re.fullmatch('[A-Za-z0-9_+.-]+',tag):raise ValueError(tag)
        links.append(dict(tm=tm,tic=next(x for x,y in maint.items()if y==tm),role='control'if tm in CAL else 'discovery',tag=tag,**{k:r[k]for k in ['hem','tel','start','end','nmeas','nights','texp','url']}))
    links.sort(key=lambda r:(r['role']!='control',int(r['tic']),-r['nmeas']))
    assert len({v['url']for v in links})==len(links)
    emit('links.csv.gz',links);print('kept stars',len(kept),'controls',len(CAL),'files',len(links),'rows',sum(v['nmeas']for v in links),'pairs',len(offsets),flush=True)
    return kept,links
def audit(kept):
    hist=H/'ref';texts=[];hashes={};hits=[]
    def register(n,b):
        hashes[n]=sha(b);texts.append((n,b.decode('utf-8','replace')))
    for fname in ['nasa_ps.dat','nasa_toi.dat','exo_toi.dat','exo_ctoi.dat']:
        p=hist/fname;hashes[fname]=digest(p)
        with p.open()as t:
            for r in csv.DictReader(t):
                tic=(r.get('tid')or r.get('TIC ID')or r.get('tic_id')or'').replace('TIC ','').strip()
                if tic not in tids:continue
                matched=r.get('pl_name')or r.get('toi')or r.get('TOI')or r.get('CTOI')or r.get('Candidate Name')
                per=r.get('pl_orbper')or r.get('Period (days)')or''
                hits.append(dict(tic=tic,source=fname,identifier=matched,period=per))
    root=Path('../refs')
    for f in [root/'exo_tree.txt',root/'sky_tree.txt',*sorted(root.glob('tess-*.md')),Path('h_README.md')]:register(f.name,f.read_bytes())
    meta=json.loads(Path('h_meta.json').read_bytes());assert str(meta['id'])=='24033274'
    for m in meta['files']:
        f=Path('h_'+m['key']);assert 'md5:'+hashlib.md5(f.read_bytes()).hexdigest()==m['checksum']
    with zipfile.ZipFile('h_exoplanets_zenodo.zip')as z:
        for n in z.namelist():
            if n.endswith(('.md','.json','.txt','.csv','.py')):register('H/'+n,z.read(n))
    keys={w:r['tic'] for r in kept for w in [r['tm'],r['source_id'],r['tic']]}
    # Safely delimit TIC IDs while accepting TIC123, TIC 123, TIC_123 and raw TSV identifiers.
    for fn,txt in texts:
        for m in re.finditer(r'(?<!\d)(?:\d{8}[+-]\d{7}|\d{5,20})(?!\d)',txt):
            if m[0]in keys:hits.append(dict(tic=keys[m[0]],source=fn,identifier=m[0],period=''))
    emit('catalog_hits.csv',hits,cols=['tic','source','identifier','period'])
    print('identifier hits',len(hits),Counter(v['source']for v in hits).most_common(8),flush=True)
    return hashes
def create():
    global tids
    if (M/'allocation.json').exists():raise ValueError('sealed')
    kept,links=records();tids={r['tic']for r in kept};hashes=audit(kept)
    (M/'catalog_refs.json').write_text(json.dumps(hashes,indent=2)+'\n')
    return kept,links
def seal():
    if (M/'allocation.json').exists():raise ValueError('sealed')
    kept=catread('stars.csv.gz');links=catread('links.csv.gz')
    scripts=['me_meta.py','me_roster.py','me_plan.py','me_tic.py','me_allocation.py','me_fetch.py']
    extra=['n.json','s.json','readme.json','selection.json','qualified.csv.gz','tic.csv.gz','tic.json','drops.csv','links.csv.gz','stars.csv.gz','component_pairs.csv','planets.csv','catalog_refs.json','catalog_hits.csv']
    files0=scripts+['mearth/'+n for n in extra]
    a=dict(utc=stamp(),stage='MEarth DR11 only, prior to any survey photometry',description='Science sample excludes earlier search fields. Positive control samples are for known-planet recovery only.',control_ids=CAL,products=len(links),rows=sum(int(x['nmeas'])for x in links),stars=len(kept),known_hosts=sum(bool(r['name'])for r in kept),holdout='All TESS data, including 2-minute and full-frame measurements. Other ground, space, and velocity archives require their own overlap review and a timestamped forecast. No test observations in scope here.',scope=['Fetch only exact MEarth-North 2011–22 and MEarth-South 2014–22 point-source table links listed in links.csv.gz. No complete survey tarball, comparison light curves, image charts or whole-site common mode.','Use BJD TDB as supplied by DR11. Primary timing search uses unflagged F=0 measurements outside realtime R>0 triggers. Alternative sensitivity checks and control recovery may report triggered measurements separately.','Known LHS 1140 b,c and LHS 3844 b positive control stars are strictly excluded from candidate search. Use both flux signs with identical windows and quality cuts.','Any close MEarth fields are discovery together and count as a shared TESS validation footprint. Archive overlap exceeds independence whenever the same photons, reductions or stars are involved.','MEarth search is exploratory, including detrending and trial thresholds. Any test requires a separate locked BJD TDB timing distribution, independent observations, decision rules and raw checksums. No novelty or validation implied.'],metadata_guard='TIC coordinate history supplemented by exact TIC ID exclusion. Sky matches use 300 arcsec plus proper motion allowances. Extra final check zero matches to K2 design/nearby/sample.csv.',final_k2=digest('../k2/design/nearby/sample.csv'),prior_tic_sky=digest(H/'data/index/coordinates.parquet'),files={n:digest(n)for n in files0})
    p=M/'allocation.json';p.write_text(json.dumps(a,indent=2,sort_keys=True)+'\n');print(p,digest(p),len(a['files']),sum(Path(n).stat().st_size for n in files0),flush=True)
if __name__=='__main__':create()
