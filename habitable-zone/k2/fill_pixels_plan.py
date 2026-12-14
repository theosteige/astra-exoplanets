"""Static C5-only directions, known controls and exact archive URLs."""
from pathlib import Path
from functools import lru_cache
import io,sys,json,os,datetime,re
import pandas as pd
import numpy as np
from acquire import A,D,sha,sample,session,stamp
from imaged_access import save,emit,read,pin
from fill_aperture_guard import PLAN
from fill_ensemble import TARGET
from check_products import address

CTRL='211331236'
PAIRS={TARGET:(53,16,1),CTRL:(15,6,3)}
CATCH='Two C5 discovery-instrument images only. No new epochs. The held-out C18 and all other campaigns and observatories stay closed.'
OUT=Path('findings/fill_pixels')
DATA=A/'fill_pixels'
BASE=D/'fill'
MJD=2_454_833.
T0=2365.2214
DUR=.093637685562064
DEPTH=.0022
REG=PLAN/'registration.json'
SEAL=PLAN/'seal.json'


def tpf_urls(e):
    assert e in PAIRS and sample()[int(e)].train==(5,)and sample()[int(e)].test==(18,)
    u=address(int(e),5,'tpf')
    return (u,u.replace('https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/'))


def prf_url(e):
    _,module,out=PAIRS[e]
    return f'https://archive.stsci.edu/missions/kepler/fpc/prf/kplr{module:02d}.{out:d}_2011265_prf.fits'


def static():
    d=read(PLAN/'overlaps.csv')
    assert d[d.lower.lt(315.)].spent.all()
    x=read(BASE/'sample.csv')
    r=x[x.epic.eq(TARGET)].iloc[0]
    f=pd.read_csv(BASE/'gaia/rs_0000.csv.gz',dtype={'source_id':str})
    q=f.loc[f.source_id.eq(str(r.source_id))].iloc[0]
    m=read(D/'stellar.csv')
    v=m.loc[m.epic.eq(CTRL)].iloc[0]
    f=f.assign(radius=np.hypot((f.ra-q.ra)*np.cos(np.deg2rad(q.dec)),f.dec-q.dec)*3600.)
    cols=['source_id','ra','dec','pmra','pmdec','phot_g_mean_mag','radius']
    emit(PLAN/'neighbors.csv',f.loc[f.radius<60.,cols].sort_values('radius'))
    known=read(BASE/'known.csv')
    pair=known[known.epic.eq(CTRL)]
    assert set(pair.source)=={'K2-117 b','K2-117 c'}
    emit(PLAN/'controls.csv',pair)
    s=[]
    for e,(ch,module,out) in PAIRS.items():
        ref=sample()[int(e)]
        if e==TARGET:prop=(q.ra,q.dec,q.pmra,q.pmdec,2017.5,'Gaia DR4')
        else:prop=(v.ra,v.dec,v.pmRA,v.pmDEC,2000.,'TIC')
        ra,dec,pmra,pmdec,epoch,tag=prop
        dt=2015.4-epoch
        lon=ra+dt*pmra/(3.6e6*np.cos(np.deg2rad(dec)))
        lat=dec+dt*pmdec/3.6e6
        guard=d[d.epic.eq(e)].sort_values('lower').iloc[0]
        move=np.hypot((float(ref.ra)-lon)*np.cos(np.deg2rad(lat)),float(ref.dec)-lat)*3600.
        near=m[m.epic.eq(str(guard.neighbor))].iloc[0]
        sep=np.hypot((near.ra-lon)*np.cos(np.deg2rad(lat)),near.dec-lat)*3600.
        motion=np.hypot(near.pmRA,near.pmDEC)
        pad=16.*(motion if np.isfinite(motion)else 5000.)/1000.
        limit=sep-pad
        assert move<3 and limit>210.
        s.append(dict(epic=e,tid=ref.tid,ra=ra,dec=dec,epoch=epoch,pmra=pmra,pmdec=pmdec,source=tag,
          ra_k2=lon,dec_k2=lat,channel=ch,module=module,output=out,campaign=5,role='discovery'if e==TARGET else'known',
          exposure='spent',test=18,other_uses='forbidden',guard_id=guard.neighbor,guard_lower=limit,guard_pad=pad,
          url=tpf_urls(e)[0],mirror=tpf_urls(e)[1],prf=prf_url(e)))
    emit(PLAN/'sample.csv',pd.DataFrame(s))
    print(pd.DataFrame(s)[['epic','tid','role','guard_id','guard_lower']].to_string(index=False))


def availability():
    # Eligibility metadata only. Never read the body of any link.
    for e in PAIRS:
        for kind,u in [('calibration',prf_url(e)),('campaign',tpf_urls(e)[0])]:
            p=PLAN/f'{e}_{kind}.json'
            if p.exists():continue
            row=dict(url=u,method='HEAD',started=stamp())
            try:
                with session().head(u,allow_redirects=False,timeout=(10,30))as r:
                    row.update(status=r.status_code,bytes=r.headers.get('Content-Length'),last=r.headers.get('Last-Modified'))
            except Exception as ex:row['exception']=type(ex).__name__
            row['finished']=stamp()
            save(p,row)
            print(e,kind,row.get('status'),row.get('bytes'),flush=True)


if __name__=='__main__':
    static()
    if '--headers'in sys.argv:availability()
