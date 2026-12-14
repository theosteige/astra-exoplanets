"""Geometric coverage and optimistic power calculation for the Praesepe field.
Never request a pixel array, header or photometric measurement.
"""
from pathlib import Path
import hashlib,io,time,sys,json
import requests,numpy as np,pandas as pd
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy.constants import c
from epic211_archive import R,RA,DEC,TOP,sha,now,put,emit
import epic211_infrared_window as ir
from urllib.parse import urlparse
D=R/'praesepe'
LOCK=D/'forecast.json'
POINT=(130.146463,18.796941)
NOISE={'LCO':1000.,'PTF':5000.}
PC=dict(name='K2-101 b',ra=130.3439097,dec=18.9338205,period=14.6762429,
        period_err=.0000201,epoch=2457152.68498770,epoch_err=.0011205,
        t14_hr=3.336,depth_ppm=749.,ingress_fraction=.15,random_seed=101,
        source='https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select%20%2A%20from%20pscomppars&format=csv',
        source_sha='badb371a007049722a0e076451c84897ebc1b1a2d800f2e4c7aa84c284d8a394')
Q_LCO='https://archive-api.lco.global/frames/'
Q_PTF='https://irsa.ipac.caltech.edu/TAP/sync'
PTFSQL=("SELECT ptffield,ccdid,nid,fid,ptfpid,obsmjd,exptime FROM ptf.ptf_procimg "
        f"WHERE CONTAINS(POINT('ICRS', {POINT[0]}, {POINT[1]}), POLYGON('ICRS', "
        "ra1, dec1, ra2, dec2, ra3, dec3, ra4, dec4)) = 1 ORDER BY obsmjd")
def posterior():
    a={k:pd.read_csv(p,float_precision='round_trip').iloc[:,:5].to_numpy() for k,p in ir.clock.items()}
    g=np.random.default_rng(PC['random_seed'])
    a['K2-101 b']=np.column_stack([g.normal(PC['epoch']-2454833.,PC['epoch_err'],4096),
        g.normal(PC['period'],PC['period_err'],4096)]+[np.full(4096,x) for x in (PC['t14_hr']/24.,PC['ingress_fraction'],PC['depth_ppm'])])
    return a
def bound():
    f=[Path(__file__).resolve(),D/'PLAN.md',TOP/'src/epic211_archive.py',Path(ir.__file__).resolve(),
        *ir.clock.values(),TOP/'praesepe211/REPORT.md']
    return dict(inputs={str(p.relative_to(TOP)):sha(p)for p in f},posterior={k:dict(median=np.median(v,axis=0).tolist(),
        sd=np.std(v,axis=0).tolist(),shape=list(v.shape),samples=hashlib.sha256(v.astype('<f8').tobytes()).hexdigest())for k,v in posterior().items()},
        query=list(POINT),direction=[RA,DEC],precision=NOISE,control=PC,scope='Metadata only')
def register():
    assert not LOCK.exists()
    put(LOCK,emit(dict(utc=now(),**bound())))
    put(LOCK.with_suffix('.sha256'),(sha(LOCK)+'  forecast.json\n').encode())
    print(sha(LOCK))
def verify():
    v=json.loads(LOCK.read_bytes());v.pop('utc')
    assert v==bound() and sha(LOCK)==LOCK.with_suffix('.sha256').read_text().split()[0]
    return sha(LOCK)
def lco():
    url=Q_LCO
    records=[];pages=[]
    while url and len(pages)<30:
        assert urlparse(url).scheme=='https' and urlparse(url).netloc=='archive-api.lco.global' and urlparse(url).path=='/frames/'
        prm=None if pages else {'covers':f'POINT({POINT[0]} {POINT[1]})','OBSTYPE':'EXPOSE','public':'true','limit':100}
        r=requests.get(url,params=prm,timeout=48,allow_redirects=False)
        assert r.status_code==200
        raw=r.json()
        pages.append(dict(page=len(pages),n=len(raw['results']),utc=now(),sha=hashlib.sha256(r.content).hexdigest()))
        for row in raw['results']:
            if row['RLEVEL']==91 and row['OBJECT']!='auto_focus':
                item={k:row[k] for k in ('id','basename','DATE_OBS','SITEID','INSTRUME','TELID','FILTER','EXPTIME','RLEVEL','PROPID','OBJECT')}
                assert 0<float(item['EXPTIME'])<2000
                records.append(item)
        url=raw.get('next')
        if url:time.sleep(1.1)
    assert not url and sum(p['n'] for p in pages)==raw['count']and len(set(x['id']for x in records))==len(records)>0
    return dict(url=Q_LCO,pages=pages,records=records)
def ptf():
    r=requests.get(Q_PTF,params={'QUERY':PTFSQL,'FORMAT':'csv','REQUEST':'doQuery','LANG':'ADQL','MAXREC':'5000'},timeout=150)
    r.raise_for_status()
    df=pd.read_csv(io.BytesIO(r.content));df.columns=df.columns.str.lower()
    assert set(df.columns)==set('ptffield ccdid nid fid ptfpid obsmjd exptime'.split())
    assert 0<len(df)<5000 and df['obsmjd'].between(54500,59500).all() and df.exptime.between(1,1000).all()
    assert not df.duplicated().any()
    return dict(url=Q_PTF,query=PTFSQL,utc=now(),sha=hashlib.sha256(r.content).hexdigest(),
        records=json.loads(df.to_json(orient='records',double_precision=15)))
def fetch():
    h=verify()
    for tag,job in [('LCO',lco),('PTF',ptf)]:
        path=D/f'{tag}.json'
        if path.exists():continue
        ans=job();put(path,emit(dict(parent=h,**ans)))
        print(tag,len(ans['records']),flush=True)
def times(tag):
    y=json.loads((D/f'{tag}.json').read_bytes())
    assert y['parent']==verify()
    df=pd.DataFrame(y['records'])
    if tag=='LCO':
        return Time([s.rstrip('Z').split('+')[0].replace(' ','T') for s in df.DATE_OBS],format='isot',scale='utc'),df.EXPTIME.to_numpy(float)
    return Time(df.obsmjd.to_numpy(float),format='mjd',scale='utc'),df.exptime.to_numpy(float)
def assess():
    h=verify()
    rows=[];curves=[]
    for tag in NOISE:
        raw,sec=times(tag);t=raw+sec*.5*u.s
        earth=get_body_barycentric('earth',t,ephemeris='builtin').xyz
        for label,p in posterior().items():
            pos=SkyCoord(*([PC['ra'],PC['dec']] if label=='K2-101 b' else [RA,DEC]),unit='deg')
            bkjd=(t.tdb.jd-2454833.)+(pos.cartesian.xyz.value@earth/c).to_value(u.day)
            a,z=ir.measure(bkjd,sec[:,None]/86400.,p)
            a['model']=label;a['archive']=tag;a['mjd_utc_start']=raw.mjd;a['exptime']=sec
            n=a[a.prob>=.01]
            rs=dict(tag=tag,model=label,n=len(a),n_overlap=len(n),cycles=sorted(map(int,n.cycle.unique())),
                nearest_min=float(abs(a.minutes).min()),peak=float(a.prob.max()),n_pad=int((a.plus2>=.01).sum()),
                n_wide=int((a.broad>=.01).sum()),any=float((z.max(axis=0)>1.e-8).mean()),
                norm=float(np.linalg.norm(a['shape'])),snr=float(np.linalg.norm(a.nominal_loss_ppm)/NOISE[tag]),
                z975_oracle=float(np.quantile(np.linalg.norm(z*p[:,4],axis=0)/NOISE[tag],.975)))
            rows.append(rs);curves.append(a)
            print(tag,label,len(a),len(n),round(rs['nearest_min'],2),rs['n_wide'],round(rs['snr'],3))
            v=np.median(p,axis=0)
            tt=v[0]+np.array([-2*v[2],0.,2*v[2]])
            check,_=ir.measure(tt,np.full((3,1),60./86400.),p)
            y=check['shape'].to_numpy()
            assert y[1]>.6 and np.max(y[[0,2]])<1.e-6
            for sign in (-1.,1.):
                assert abs(y@(1-(1.-sign*.001*y))/(y@y)-sign*.001)<1.e-12
    put(D/'windows.csv',pd.concat(curves).to_csv(index=False,float_format='%.12g').encode())
    put(D/'coverage.json',emit(dict(parent=h,inputs={tag:sha(D/f'{tag}.json') for tag in NOISE},windows=sha(D/'windows.csv'),results=rows)))
if __name__=='__main__':
    assert __debug__
    {'register':register,'verify':lambda:print(verify()),'fetch':fetch,'assess':assess}[sys.argv[1]]()
