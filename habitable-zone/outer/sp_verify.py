"""Independent static alias, astrometric and cross-register projections."""
from sp_claims import *
def run():
    protect()
    dr4=read(PUBLIC/'dr4.csv.gz')
    q=next(v for v in roster()if v['target_name']=='Gl699')
    ra=num(q['ra16'])+1.5*num(q['pmra'])/3600000./np.cos(np.radians(num(q['dec16'])))
    dec=num(q['dec16'])+1.5*num(q['pmdec'])/3600000.
    cols=','.join(dr4[0].keys())
    sql="SELECT TOP 20 "+cols+" FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.10f,%.10f,0.0033333)) AND phot_g_mean_mag<13"%(ra,dec)
    a=fetch('dr4_barnard','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
    print([(r['source_id'],r['parallax'],r['ruwe'])for r in a],flush=True)
    if len(a)==1:dr4+=a
    points=[]
    for x in roster():
        target=x['target_name'];s,=[v for v in dr4 if dist(pos(x,num(v['ref_epoch'])),sky(v))<3.]
        angular=dist(pos(x,num(s['ref_epoch'])),sky(s))
        pm=math.hypot(num(s['pmra'])-num(x['pmra']),num(s['pmdec'])-num(x['pmdec']))
        z=dict(name=target,GCNS3=x['source_id'],DR4=s['source_id'],sep=angular,ruwe3=x['ruwe'],ruwe4=s['ruwe'],IPD4=s['ipd_frac_multi_peak'],
               parallax=x['plx'],plx4=s['parallax'],dpm=pm,unstable=s['unreliable_astrometry'])
        if pm>50 or abs(num(s['parallax'])-num(x['plx']))>6.:raise ValueError('DR4 mismatch')
        points.append(z)
    write(SP/'astrometry.csv',points)
def prior():
    protect();targets=roster();t=[]
    for p in sorted((INF/'predictions').glob('frozen*.json')):
        reg=raw(p)['predictions'];assert len(reg)in (8,13)
        for z in reg:
            sep,i=min((min(dist(pos(x,epoch),sky(z)) for epoch in (2000.,2016.,2022.,2027.)),j)for j,x in enumerate(targets))
            same=idstring(z['spirou_target_name'])in {idstring(r['target_name'])for r in targets}
            if sep<400. or same:raise ValueError('prior prediction conflict')
            t.append(dict(source=p.name,lock=dig(p),prior=z['spirou_target_name'],nearest=targets[i]['target_name'],arcsec=round(sep,2)))
    write(SP/'claims_guard.csv',t);print(len(t),min(z['arcsec']for z in t))
    u=[]
    for p in sorted((INF/'data').rglob('*.csv')):
        with p.open()as f:header=next(csv.reader(f))
        if not {'uri','bjd'}.issubset(header):raise ValueError('unknown prior schema')
        u.append(dict(path=str(p.relative_to(INF)),columns='uri bjd'+(' v_uri t_uri'if 'v_uri'in header else ''),header=sha(','.join(header).encode()),size=p.stat().st_size))
    write(SP/'prior_files.csv',u)
def missing_alias():
    q='https://exofop.ipac.caltech.edu/tess/target.php?id=471012369&json'
    f=PUBLIC/'alias.json'
    if f.exists():return
    d,b=get(q)
    if d.get('status')==429:raise RuntimeError('rate limit')
    try:
        r=json.loads(b);a=r.get('basic_info',{});d.update(format='json',name=a.get('star_names',''),tois=len(r.get('tois',[])),ctois=len(r.get('ctois',[])))
    except Exception:
        s=' '.join(re.sub(r'<[^>]+>',' ',b.decode('utf-8','ignore')).split())
        d.update(format='non-json',redirect='122868995'in s,retired=any(k in s.lower()for k in ('duplicate','deprecated','merged')))
    jwrite(f,d);print(d.get('format'),d.get('status'),d.get('redirect'),d.get('retired'))
if __name__=='__main__':prior();run();missing_alias()
