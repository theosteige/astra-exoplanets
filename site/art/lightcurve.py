"""Make the interactive shadow and light curve from the saved fit.

Usage with the analysis environment:
    python art/lightcurve.py ../release/TOI-2215
Pass --check to compare against the shipped data without writing.

No new fit is made. Project each stored orbit 2.4 h to either side of its own
inferior conjunction. Compute the limb-darkened instantaneous flux. Then take
the pointwise medians of x, y and flux separately. The 30-minute discovery
points are copied unchanged from the research release.
"""
from pathlib import Path
import argparse
import csv
import json
import math
import numpy as np
from astropy.constants import GM_sun, R_sun
from batman._quadratic_ld import _quadratic_ld

HERE = Path(__file__).resolve().parents[1]


def rebuild(root):
    visits = json.loads((root/'figures/visit_data.json').read_text())
    discovery = visits['pdc']['fold']['discovery']['30']
    cycle = [x['cy'] for x in visits['pdc']['rows']]
    assert len(cycle) == 9 and len(discovery) == 22 and max(cycle)-min(cycle)==155
    clocks = json.loads((root/'inputs/clocks.json').read_text())
    with np.load(root/'inputs/joint.npz',allow_pickle=False) as raw:
        draws = dict(zip(raw['names'].tolist(),raw['coord'].T))
        assert len(raw['coord']) == 62208 and len(np.unique(raw['seed'])) == 4
    with (root/'checks/summary.csv').open() as f:
        mid = {r['name']:float(r['mid']) for r in csv.DictReader(f) if r['tag']=='rotation'}
    # Same coordinate definitions as the release's model.summary_draws.
    period = clocks[0]['period']+(draws['right0']-draws['left0'])/(max(cycle)-min(cycle))
    k = draws['k0']
    b = (1+k)*draws['eta0']
    ec,es = draws['ecos0'],draws['esin0']
    e = np.hypot(ec,es)
    omega = np.arctan2(es,ec)
    a = (GM_sun.value*(86400./(2.*math.pi))**2)**(1/3)/R_sun.value
    a = a*(draws['mstar']*period**2)**(1/3)/draws['rstar']
    ci = b*(1+es)/((1-e*e)*a)
    hours = period*24/math.pi*np.sqrt(1-e*e)/(1+es)*np.arcsin(
        np.sqrt(((1+k)**2-b*b)/(1-ci*ci))/a)
    for key,x in (('period0',period),('k0',k),('b0',b),('hours0',hours)):
        np.testing.assert_allclose(np.median(x),mid[key],rtol=1.e-8)
    times = np.arange(-240,241)/100.
    half = len(times)//2
    q = np.sqrt(1-e*e)
    s,c = np.sin(omega),np.cos(omega)
    E0 = np.arctan2(q*c,e+s)
    M0 = E0-e*np.sin(E0)
    u,v = draws['u'],draws['v']
    # Work in blocks to limit memory. Flux and sky positions are computed
    # from identical orbital coordinates for every time in every draw.
    out=[]
    for j in range(0,len(times),36):
        dt = times[j:j+36]/24.
        M = M0[:,None]+2*np.pi*dt[None,:]/period[:,None]
        E = E0[:,None]+2*np.pi*dt[None,:]/period[:,None]
        for _ in range(5):
            E -= (E-e[:,None]*np.sin(E)-M)/(1-e[:,None]*np.cos(E))
        assert np.max(np.abs(E-e[:,None]*np.sin(E)-M))<2.e-12
        d,g = np.cos(E)-e[:,None], q[:,None]*np.sin(E)
        y = (d*s[:,None]+g*c[:,None])*a[:,None]
        assert np.min(y)>0
        y *= ci[:,None]
        x = -(d*c[:,None]-g*s[:,None])*a[:,None]
        r = np.hypot(x,y)
        flux = np.zeros_like(r)
        for i in np.flatnonzero(r.min(axis=1)<1.+k):
            flux[i] = (_quadratic_ld(r[i],k[i],u[i],v[i],1)-1.)*1e6
        for t,f,dx,dy in zip(times[j:j+36],np.median(flux,0),np.median(x,0),np.median(y,0)):
            out.append([float(t),round(float(f),3),round(float(dx),7),round(float(dy),7)])
        del E,M,d,g,y,x,r,flux
    assert abs(out[half][1]+mid['depth0'])<.01
    assert abs(out[half][3]-mid['b0'])<1e-6
    assert all(a[2] < b[2] for a,b in zip(out,out[1:]))
    in_transit=[row for row in out if row[1]<-.01]
    assert abs(in_transit[-1][0]-in_transit[0][0]-mid['hours0'])<.022
    print('Joint model · 62,208 draws · '+str(len(out))+' time samples · '+str(-out[half][1])+' ppm at conjunction')
    return {'samples':[a[:2] for a in discovery],'model':out}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('release',type=Path)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    data=rebuild(args.release)
    output=HERE/'web/transit.json'
    if args.check:
        saved=json.loads(output.read_text())
        assert saved['samples']==data['samples']
        np.testing.assert_allclose(saved['model'],data['model'],rtol=1.e-7,atol=.0011)
        print('Transit data verified')
    else:
        output.write_text(json.dumps(data,separators=(',',':'))+'\n')

