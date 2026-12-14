"""TESSCut discovery-only request wrapper. All downloads use the locked role schedule."""
from acquisition import *
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import constants,units
from astropy.utils import iers
import requests,zipfile,warnings
iers.conf.auto_download=False
C=Path('discovery_cuts')
def decode(response,r,s,cam,ccd):
    with zipfile.ZipFile(io.BytesIO(response))as z:
        assert len(z.namelist())==1
        name=z.namelist()[0];raw=z.read(name)
    with warnings.catch_warnings(),fits.open(io.BytesIO(raw),memmap=False)as f:
        warnings.simplefilter('ignore')
        p=f[0].header;h=f[1].header;a=f[1].data
        assert int(p['SECTOR'])==s and int(p['CAMERA'])==cam and int(p['CCD'])==ccd
        assert h['BJDREFI']==2457000 and h['TIMESYS']=='TDB'and h['TIMEPIXR']==.5
        t=a['TIME'].astype(float);corr=a['TIMECORR'].astype(float)
        tm=t-corr;ym=2000+(np.nanmedian(t)+2457000-2451545)/365.25
        dec=r.dec+(ym-2016.)*r.pmdec/3.6e6
        ra=r.ra+(ym-2016.)*r.pmra/3.6e6/np.cos(np.deg2rad(r.dec))
        w=WCS(f[2].header,naxis=2)
        x,y=map(float,w.world_to_pixel_values(ra,dec))
        assert 2<x<6 and 2<y<6,(x,y)
        rd=np.array([[ra+1./3600/np.cos(np.deg2rad(dec)),dec],[ra,dec+1./3600]])
        matrix=w.all_world2pix(rd,0)-np.array([x,y])[None,:]
        direction=xyz(ra,dec)[0]
        grid=np.arange(np.nanmin(tm)-1,np.nanmax(tm)+1,.10)
        pos=get_body_barycentric('earth',Time(grid+2457000,format='jd',scale='tdb')).xyz
        correction=direction@((pos/constants.c).to_value(units.day))
        tnew=tm+np.interp(tm,grid,correction)
        pixels=a['FLUX'].astype('f4');quality=a['QUALITY'].astype('i4')
        assert pixels.shape[1:]==(9,9)
        science=hashed(pixels.tobytes()+quality.tobytes()+t.tobytes()+corr.tobytes())
        native=dict(time=tnew,x=x,y=y,flux=pixels,quality=quality,dt=h['TIMEDEL'],matrix=matrix)
        doc=dict(science_sha256=science,fits_sha256=hashed(raw),archive_sha256=hashed(response),name=name,n=len(t),x=x,y=y,ra=ra,dec=dec,obs_year=ym,dt=h['TIMEDEL'],start=float(np.nanmin(tnew)),end=float(np.nanmax(tnew)),camera=cam,ccd=ccd,correction_sec=float(np.nanmedian(tnew-t))*86400)
        return native,doc
def endpoint(r,s):
    return f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={r.ra:.8f}&dec={r.dec:.8f}&x=9&y=9&units=px&sector={s}'
def retrieve(r,s,c,h,k,planned):
    assert (s,c,h,k)in planned and ((k=='D'and 1<=s<=55)or(k=='T'and 56<=s<=96))
    g=r.source_id;raw=read(paths(g)[1])
    assert raw['split']==SPLIT and not raw['skip']and str(s)in raw['sectors']and raw['sectors'][str(s)]['role']==k
    assert not (Path('forecasts')/f'{g}.json').exists()
    p=C/f'{g}_{s}.npz';m=p.with_suffix('.json')
    if p.exists():assert sha(p)==read(m)['sha256'];return
    guard();full=endpoint(r,s);stamp=utc()
    res=session().get(full,timeout=(15,135));res.raise_for_status()
    archive,q=decode(res.content,r,s,c,h)
    o=io.BytesIO();np.savez_compressed(o,**archive);b=o.getvalue()
    q.update(sha256=hashed(b),s=s,g=g,url=full,requested=stamp,received=utc(),role=k,split=SPLIT)
    atomic(m,(json.dumps(q,indent=1)+'\n').encode());atomic(p,b)
    print('D-CUT',r.survey_id,s,q['n'],round(q['x'],3),round(q['y'],3),q['science_sha256'],flush=True)
def run(args):
    w=jobs();C.mkdir(exist_ok=True)
    for name in args:
        idx=int(name.split('.')[0]);r,planned=list(w.values())[idx-1]
        assert idx==r.survey_id
        meta=read(paths(r.source_id)[1])
        for s,c,h,k in planned:
            if str(s)not in meta['sectors']:continue
            if '.'in name and s not in map(int,name.split('.')[1:]):continue
            try:retrieve(r,s,c,h,k,planned)
            except requests.RequestException as e:print('failed',idx,s,repr(e)[:180],flush=True)
if __name__=='__main__':run(sys.argv[1:])
