"""Geometric and operational context from the public mission notes. No telescope measurements."""
import csv,json
import numpy as np
from pathlib import Path
from acquire import sha,session
from block19_catalog import pin
from c12_predictive import BASE,EPIC,TREF

NASA='https://keplergo.github.io/KeplerScienceWebsite/'
FILES={'direct':'c1479cd7d10ff2941ceef2404ac5ab503cc8c76d2006f2ebd5f2a72d23bc194a',
       'ghost':'ae66e5f8afab64a8eb602e13ef5c7396b2a6efe2f883125b7dd2d174e43bf1e1'}
DEST=BASE/'arm_diagnostics'


def geometry():
    with open('design/unused19/sample.csv')as f:r,=[row for row in csv.DictReader(f)if row['epic']==str(EPIC)]
    ra,dec=map(float,(r['ra'],r['dec']))
    base=54832.5
    natural=2957.3312598226+base
    safe=(57785.62917,57790.86597)
    assert safe[0]<natural-.1<natural+.1<safe[1]
    out=dict(epic=EPIC,ra=ra,dec=dec,frame='2016 ICRS, static',
            source=NASA+'k2-data-release-notes.html#k2-campaign-12',
            safe_mjd_utc=safe,missing_engineering_start_mjd_utc=57778.344,
            natural_gap_approx_mjd=natural,registered_center_approx_mjd=base+TREF,
            tolerance_d=.1,note='Approximate BKJD + 54832.5, 0.1 d tolerance comfortably exceeds the light time and clock corrections.')
    assert base+TREF+.1<out['missing_engineering_start_mjd_utc']
    for name,expected in FILES.items():
        url=NASA+'images/release-notes/c12/c12_mars_'+name+'.txt'
        r=session().get(url,timeout=(10.,30.));r.raise_for_status()
        assert sha(r.content)==expected
        rows=[[float(x)for x in l.split('|')[2:5]]for l in r.text.splitlines()if l.split('|')[0].strip().isdigit()]
        t,a,d=np.array(rows).T
        sep=np.rad2deg(np.arccos(np.sin(np.deg2rad(dec))*np.sin(np.deg2rad(d))
           +np.cos(np.deg2rad(dec))*np.cos(np.deg2rad(d))*np.cos(np.deg2rad(a-ra))))
        side=abs(t-(base+TREF))<.1
        assert len(t)>1000 and int(side.sum())>=8
        j=int(np.argmin(sep))
        out[name]=dict(url=url,sha256=expected,n=len(t),closest_deg=float(sep.min()),
               closest_mjd=float(t[j]),prediction_region_min_deg=float(min(sep[side])))
    p=DEST/'geometry.json'
    pin(p,(json.dumps(out,indent=2)+'\n').encode())
    print(out)


if __name__=='__main__':geometry()
