"""Apply incremental position reservations before a counts-only ZTF inventory."""
from gx_active import *
from zx_fields import *
from sp_positions import move
def valid():
    safe()
    roster=U/'matched.csv.gz'
    if dig(roster)!=json.loads(Path('trappists/time_lock.json').read_bytes())['files'][str(roster)]:raise ValueError('Gaia roster')
    a=read(roster);n=len(a);tag=[labels_only(u)for u in a]
    xyz=np.vstack([[pos(t,e)for t in a]for e in YEARS])
    sources=['../astra-exoplanets/habitable-zone/frontier/stars.csv.gz','../ttv/gap/proposal.csv','../ttv/ngts/mirror/all_guard.csv','trappists/fresh.csv','trappists/stars.csv','../k2/design/imaged/sample.csv']
    log=[];skip=set()
    for name in sources:
        f=Path(name);fields0=[k for k in ['tic','tid','source_id','Gaia','tier','ra','dec','ra16','dec16','pmra','pmdec']if k in columns(f)]
        rows=[r for r in fieldlist(f,fields0)if r.get('tier')!='check']
        tags=set().union(*(labels_only(t)for t in rows));points=[]
        for t in rows:
            for suffix in ('16',''):
                if not np.isfinite(num(t.get('ra'+suffix))+num(t.get('dec'+suffix))):continue
                points.extend(track(t,vec(num(t['ra'+suffix]),num(t['dec'+suffix]))))
        if not points:raise ValueError('missing guard positions '+str(f))
        metric=cKDTree(points).query(xyz)[0].reshape(len(YEARS),n).min(axis=0)*206265.
        veto=[a[j]['source_id']for j,km in enumerate(metric)if km<=400. or tags&tag[j]]
        skip.update(veto);log.append(dict(name=name,sha256=dig(f),n=len(rows),nearest=round(min(metric),6),blocked=' '.join(veto)))
    write(Z/'incremental.csv',log)
    open0=[]
    for t in a:
        if t['source_id']in skip or num(t['dec16'])< -30. or abs(num(t['galactic']))<=7.:continue
        ra,dec,u,v=[num(t[k])for k in ['ra16','dec16','pmra','pmdec']]
        mag=num(t['G']);rguess=mag+.18
        rad=2.2+4.5*np.hypot(u,v)/1000.
        if rad>9. or num(t['ruwe4'])>=1.25:continue
        d=num(t['depth16']);priority=d/max(3800.,8000.*10**(.32*(rguess-15.)))*np.sqrt(5./num(t['pin']))
        open0.append(dict(source_id=t['source_id'],ra16=ra,dec16=dec,pmra=u,pmdec=v,ra=(ra+5.5*u/3.6e6/np.cos(np.radians(dec)))%360.,dec=dec+5.5*v/3.6e6,cone=rad,G=mag,pin=t['pin'],pout=t['pout'],radius=t['radius'],mass=t['mass'],priority=priority))
    open0.sort(key=lambda x:(-x['priority'],x['source_id']));write(Z/'pool.csv.gz',open0)
    print('static counts',len(a),'incremental conflicts',len(skip),'eligible',len(open0),'G<16',sum(t['G']<16 for t in open0))
    print([(r['name'],r['n'],r['nearest'])for r in log])
if __name__=='__main__':valid()
