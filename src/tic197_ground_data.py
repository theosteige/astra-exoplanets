"""Public independent survey light curves for WT 813. TAP responses checked for truncation."""
from additional_surveys import *
from astropy.io import fits
from astropy.coordinates import get_body_barycentric,SkyCoord
from astropy.time import Time
from astropy import units as u,constants as c
R=Path('data/sparse/197591675/independent');R.mkdir(exist_ok=True)
D=Path('results/tic197591675/ground')
NG='NGTSJ214716.4-403403'
WASP='1SWASP J214716.21-403404.6'
def ngcat():return pd.read_csv(base/'wt813_safcat.NGTS_SOURCE_CAT_V2.csv.gz')
def ngts(src=NG,request=None):
    assert src.replace('-','').replace('.','').isalnum()
    q="SELECT * FROM safcat.NGTS_LC_V2 WHERE SOURCE_ID='"+src+"'"
    if request:q+=' AND '+request
    url=H+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=400000,QUERY=q),quote_via=quote)
    dst=R/(src+('_'+sha(request.encode())[:10] if request else '')+'.csv.gz')
    h=document(url,dst,lambda b:b.startswith(b'SOURCE_ID') and b'<html' not in b[:200],gz=True)
    d=pd.read_csv(io.BytesIO(h))
    assert len(d)<400000 and d.SOURCE_ID.eq(src).all()
    assert np.isfinite(d.HJD).all()
    if not request and src in ngcat().SOURCE_ID.values:
        n=ngcat().set_index('SOURCE_ID').loc[src].NPTS_TOTAL
        if n!=len(d):raise ValueError((src,n,len(d)))
    return d.sort_values('HJD').reset_index(drop=True)
def wasp(src=WASP):
    h=pd.read_csv(base/'wt813_superwasptimeseries.csv.gz').set_index('sourceid').loc[src]
    f=src+'.fits'
    url=T.split('TAP')[0]+'data/ETSS/SuperWASP/FITS/DR1/'+h.tile+'/'+f
    b=document(url,R/f,lambda b:b[:6]==b'SIMPLE')
    with fits.open(io.BytesIO(b)) as z:
        d=pd.DataFrame({k:z[1].data[k].astype(float) for k in z[1].data.names if z[1].data[k].dtype.kind in 'ifu'})
        assert len(d)==h.npts
        return d
def bjd(hjd):
    # Use a daily grid of Sun-barycenter delay. Error of interpolation is
    # negligible for this light curve. Convert HJD UTC to BJD TDB.
    x=np.asarray(hjd)
    grid=np.arange(np.floor(x.min())-1,np.ceil(x.max())+2.)
    n=SkyCoord(*C['wt813'],unit='deg').cartesian.xyz
    b=get_body_barycentric('sun',Time(grid,format='jd',scale='utc')).xyz
    shift=np.interp(x,grid,((n@b)/c.c).to_value(u.d))
    return Time(x,format='jd',scale='utc').tdb.jd-2457000.+shift
def coverage(s):
    a=ngts() if s=='ngts' else wasp()
    if s=='ngts':
        h=a.HJD.values;ok=a.FLAG.eq(0).values
    else:
        h=a.TMID.values/86400.+2453005.5;ok=np.ones(len(a),bool)
    print(s,len(a),h.min(),h.max(),'unflagged',ok.sum(),flush=True)
    if s=='wasp':print(a.columns.tolist())
    else:print(a.FLAG.value_counts().head().to_dict())
    v=bjd(h)
    tab=pd.read_csv(D/'tess_times.csv')
    rows=[]
    for r in tab.itertuples():
        dx=(v-r.center_btjd)*24.
        if np.min(abs(dx))>18.:continue
        m=(dx>=-1.67)&(dx<1.67);q=(abs(dx)<6.)&ok
        rows.append(dict(survey=s,n=r.n,utc=r.center_utc,nearest=round(dx[np.argmin(abs(dx))],4),inside=sum(m),clear=sum(m&ok),
           outer=sum(~m&q),first=min(dx[q],default=np.nan),last=max(dx[q],default=np.nan)))
    z=pd.DataFrame(rows)
    z.to_csv(D/f'{s}_dates.csv',index=False)
    print(z.round(3).to_string(index=False))
if __name__=='__main__':
    for s in sys.argv[1:]:
        coverage(s)
