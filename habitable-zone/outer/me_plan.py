"""Metadata-only Gaia/MEarth/TIC identity joins and explicit archive reuse guard."""
from me_roster import *
from ch_inventory import sep
import pandas as pd
from pathlib import Path
H=Path(os.environ['HIST'])
EXTRA=['../k2/design/latek/sample.csv','../k2/tmp/near_gaps.csv']
CAND=CATS+['target_list.csv']+EXTRA
GC=H/'../data/derived/gcns.parquet';LOCAL=H/'data/index/local.parquet'
def catread(f):
    with gzip.open(M/f,'rt')as z:return list(csv.DictReader(z))
def normalized(k):return str(k).strip().replace('2MASS J','').replace('2MASSJ','')
def guardfiles(active):
    why=defaultdict(set);over=[]
    for fn in CAND:
        hits=match(active,fn,300.)
        for h in hits:h['source']=fn;why[h['tm']].add(fn)
        over+=hits
    return why,over
def cache():
    used=set()
    for n in ['lc','prep','sparse','focused','tpf','dv']:
        for p in (H/'data'/n).glob('*'):
            t=p.name.split('.')[0]
            if t.isdigit():used.add(int(t))
    return used
def read_catalog():
    col='source_id ra dec parallax parallax_error pmra pmdec phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag ruwe ipd_frac_multi_peak gcns_prob wd_prob name_2mass j_m_2mass k_m_2mass k_msig_2mass'.split()
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    g=pd.read_parquet(GC,columns=col,engine='pyarrow');g=g[g['name_2mass'].notna()].copy()
    g['mk']=g.k_m_2mass+5*np.log10(g.parallax/100.)
    x=g.phot_bp_mean_mag-g.phot_rp_mean_mag
    g['tmag']=g.phot_g_mean_mag-.00522555*x**3+.0891337*x**2-.633923*x+.0324473
    k=g.mk;g['rad']=1.9515-.3520*k+.01680*k*k
    g['mass']=10**np.polynomial.polynomial.polyval(k-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
    seq=[x.split()for x in Path('../ffi/mamajek.txt').read_text().splitlines()if x.startswith('M')and len(x.split())>=30 and x.split()[0].endswith('V')]
    g['teff']=np.interp(k,[float(x[22])for x in seq],[float(x[1])for x in seq])
    local=pd.read_parquet(LOCAL,columns='tic source_id n secmin secmax ntce tmag ra16 dec16'.split(),engine='pyarrow')
    return g,local
def build():
    if (M/'allocation.json').exists():raise ValueError('already frozen')
    allr=files();joined=defaultdict(list)
    for row in allr:joined[group(row)].append(row)
    r0=[]
    for m,rs in joined.items():
        r=max(rs,key=lambda h:h['nmeas']);count=sum(h['nmeas']for h in rs)
        if count<1500:continue
        r0.append(dict(**r,total=count,ntel=len(rs),max_night=max(h['nights']for h in rs)))
    why,over=guardfiles(r0)
    g,tic=read_catalog();k2={}
    tab=g[g.name_2mass.isin(list(joined))]
    for r in tab.itertuples():
        t=r.name_2mass
        if t in k2:k2[t]=None
        else:k2[t]=r
    mapid=defaultdict(list)
    for r in tic.itertuples():mapid[r.source_id].append(r)
    old=cache();oldc=tic[tic.tic.isin(old)]
    priors=defaultdict(list)
    for r in read(H/'results/ps_compact.csv'):
        if r['gaia_dr3_id']:priors[r['gaia_dr3_id'].split()[-1]].append(r)
    print('historical target dirs',len(old),len(oldc),'GCNS',len(g),'2MASS',len(k2),flush=True)
    x=xyz(oldc.ra16.to_numpy(),oldc.dec16.to_numpy());tree=cKDTree(x)
    ids=[];reject=Counter();catalog=[]
    for h in r0:
        key=group(h)
        if key in why:reject['prior fields']+=1;continue
        if not k2.get(key):reject['Gaia identity']+=1;continue
        r=k2[key];gaia=str(r.source_id);g0=math.hypot(h['pmra'],h['pmdec'])
        d=sep(r.ra,r.dec,h['ra']+.016*h['pmra']/3600./math.cos(math.radians(h['dec'])),h['dec']+.016*h['pmdec']/3600.)
        if d>5.:reject['position']+=1;continue
        if not (5.7<r.mk<10.1 and .08<=r.mass<=.55 and .090<=r.rad<=.50 and 2600.<=r.teff<=3900. and r.gcns_prob>.5 and r.ruwe<1.6 and r.ipd_frac_multi_peak<=10 and r.wd_prob<.5):reject['photometric preselection']+=1;continue
        refs=priors[gaia];name=refs[0]['hostname']if refs else ''
        ids0=mapid[r.source_id]
        if len(ids0)>1:reject['duplicate TIC']+=1;continue
        tag=ids0[0]if ids0 else None
        if tag and tag.tic in old:reject['prior target']+=1;continue
        dist,j=tree.query(xyz(r.ra,r.dec));arc=float(dist[0]*206264.806)
        if arc<300+.03*g0:reject['prior neighbor']+=1;continue
        if h['max_night']<45:reject['few nights']+=1;continue
        teff,rad,mass=r.teff,r.rad,r.mass
        if refs:
            k=refs[0];teff=num(k['st_teff'],teff);rad=num(k['st_rad'],rad);mass=num(k['st_mass'],mass)
        pin,pr,pg,pout=periods(teff,rad,mass)
        if pin>40. or teff<2600. or teff>3900.:reject['HZ range']+=1;continue
        tid=int(tag.tic)if tag else(int(refs[0]['tic'])if refs and refs[0]['tic']else'')
        u=dict(tm=key,name=name,source_id=gaia,tic=tid,ra=r.ra,dec=r.dec,pmra=r.pmra,pmdec=r.pmdec,dist_pc=1000./r.parallax,offset=d,old_sep=arc,j=r.j_m_2mass,k=r.k_m_2mass,tmagnitude=r.tmag,mk=r.mk,rad=rad,mass=mass,teff=teff,ruwe=r.ruwe,ipd=r.ipd_frac_multi_peak,pin=pin,pgh=pr,pmax=pg,pout=pout,ntess=tag.n if tag else 0,last=tag.secmax if tag else '',ntce=tag.ntce if tag else '',ntel=h['ntel'],nmeas=h['total'],nights=h['max_night'],spt=h['spt'],known=' '.join(k['pl_name']for k in refs))
        catalog.append(u)
    catalog.sort(key=lambda h:-h['nmeas']);write('qualified.csv.gz',catalog);write('overlap_guard.csv.gz',over)
    print('base',len(r0),'pass',len(catalog),'rejected',dict(reject),flush=True)
    for n in [1500,2000,3000,5000,10000,20000]:
        a=[x for x in catalog if x['nmeas']>=n];print(n,len(a),sum(bool(x['name'])for x in a),sum(bool(x['ntess'])for x in a),sum(x['ntess']>=3 for x in a),sum(x['nmeas']for x in a),flush=True)
    for x in catalog:
        if x['name']:print(x['tm'],x['name'],x['tic'],round(x['pin'],2),x['ntess'],x['nmeas'],x['nights'],flush=True)
    nearest=min((sep(x['ra'],x['dec'],130.14671,18.79649),x['tm'])for x in allr)
    d=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sources=len(joined),files=len(allr),epic_211904757_nearest=nearest,initial=len(r0),rejected=dict(reject),qualified=len(catalog),prior_history_digest=sha(json.dumps(sorted(old)).encode()),guards={f:digest(f)for f in CAND},metadata={'GCNS':digest(GC),'TIC':digest(LOCAL),'MK':digest('../ffi/mamajek.txt'),'ps':digest(H/'results/ps_compact.csv')})
    (M/'selection.json').write_text(json.dumps(d,indent=2)+'\n')
if __name__=='__main__':build()
