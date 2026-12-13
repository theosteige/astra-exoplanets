"""Independent, fixed-ephemeris check of the 14.245 d signal on TIC 425561347.

Run with Python 3.12, numpy, requests and astropy. Reads public MAST FITS
in memory. --local substitutes compact columns from the private companion
package, when available. No network writes. Run from any working directory.
This is a transparent check of the flux deficit, not a blind search, transit
fit, signal-to-noise calibration or validation.
"""
from pathlib import Path
import argparse,hashlib,json,io
import numpy as np
HERE=Path(__file__).resolve().parent
# Four-sector forecast, held fixed even in S13. Units are BTJD and days.
T0=2044.139067028772
P=14.245154326208546
D=3.566723795601657/24.
PRIOR=[(2040.86724604,5.77720561003,2.58/24.),(3803.208645,2.216136906,1.60/24.)]
def dt(t,p,e):return (t-e+.5*p)%p-.5*p
def get_file(k,m,local):
    if local:
        with np.load(local/m['file'],allow_pickle=False)as f:return dict(f)
    import requests
    from astropy.io import fits
    url=m['url']
    if not url.startswith(('https://stpubdata.s3.amazonaws.com/tess/public/','https://archive.stsci.edu/hlsps/qlp/')):
        raise ValueError('unexpected host')
    r=requests.get(url,timeout=(20,120))
    r.raise_for_status()
    if hashlib.sha256(r.content).hexdigest()!=m['archive_sha256']:raise ValueError('archive product changed')
    with fits.open(io.BytesIO(r.content),memmap=False)as h:
        if int(h[0].header['TICID'])!=425561347:raise ValueError('wrong target')
        if int(h[0].header['SECTOR'])!=int(k):raise ValueError('wrong sector')
        return {s:h[1].data[s].copy()for s in ('TIME','QUALITY',m['corrected'],'SAP_FLUX')}
def visits(a,field):
    t=a['TIME'].astype(float)
    y=a[field].astype(float)
    use=np.isfinite(t+y)&(a['QUALITY']==0)&(y>0.)
    eligible=use.copy()
    for e,p,d in PRIOR:use&=abs(dt(t,p,e))>.85*d
    cycles=np.unique(np.rint((t[eligible]-T0)/P)).astype(int)
    for n in cycles:
        x=t-(T0+n*P)
        out=use&(abs(x)<3*D)&(abs(x)>.69*D)
        if min((out&(x<0)).sum(),(out&(x>0)).sum())<3:continue
        keep=use&(abs(x)<.25)
        core=keep&(abs(x)<.42*D)
        if core.sum()<3:continue
        slope,intercept=np.polyfit(x[out],y[out],1)
        rel=(y/(intercept+slope*x)-1.)*1.e6
        yield int(n),float(-rel[core].mean()),np.c_[x[keep]*24.,rel[keep]]
def combine(windows):
    # Per-visit means are averaged at equal weights. Error bars describe
    # inter-visit dispersion of a bin with multiple contributing visits.
    z=[]
    for h in np.arange(-5.75,6.,.50):
        a=[]
        for x in windows:
            q=x[abs(x[:,0]-h)<.25,1]
            if len(q):a.append(q.mean())
        if len(a)==1:z.append([float(h),round(float(a[0]),2)])
        if len(a)>=2:z.append([float(h),round(float(np.mean(a)),2),round(float(np.std(a,ddof=1)/np.sqrt(len(a))),2)])
    return z
def run(local=None):
    series={'search':[],'early':[]}
    out={'visits':[]}
    sources=json.loads((HERE/'sources.json').read_text())
    for k,m in sources.items():
        a=get_file(k,m,local)
        other={n:d for n,d,xy in visits(a,'SAP_FLUX')}
        for n,d,xy in visits(a,m['corrected']):
            out['visits'].append(dict(sector=int(k),cycle=n,core_ppm=round(d,2),sap_ppm=round(other[n],2)))
            series['early' if int(k)==13 else 'search'].append(xy)
    out['plot']={k:combine(v)for k,v in series.items()}
    if [v['cycle'] for v in out['visits']] != [0,1,76,77,124,125,128,-26]:
        raise ValueError('unexpected visit coverage after masking prior transits')
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--local',type=Path,help='directory with compact photometry exports')
    p.add_argument('--json',action='store_true',help='print machine-readable result')
    args=p.parse_args()
    result=run(args.local)
    if args.json:
        print(json.dumps(result,indent=2))
    else:
        for d in result['visits']:print(d)
        ref=json.loads((HERE/'measured.json').read_text())
        if result!=ref:raise ValueError('compare to measured.json before use')
        print('Matched archived visit and half-hour bin measurements.')
