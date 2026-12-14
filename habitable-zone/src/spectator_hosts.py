"""Static recheck of the two Spectators discovery hypotheses.

Gaia DR3 parallaxes were fixed during screening. PS1 and 2MASS photometry
are used with empirical M-dwarf radius, mass and bolometric corrections.
The alternative corrections share data. They are never averaged as independent.
"""
from pathlib import Path
from xml.etree import ElementTree as ET
import hashlib, json, gzip, sys
import pandas as pd
import numpy as np
from select_stars import hz_bound
from coherent_plan import ROOT, freeze, js, H

DATA=ROOT/'k2/design/spectators/footprints'
RUN=[('212464711','392465903','3606951335188936960','13402823-1329198',11.913467,.956),
     ('211840719','20421452','662184283739811328','08291526+1753302',12.376451,1.074)]
def stash(ep,t):
    out=ROOT/'provenance/fields'/('spec'+ep)
    for b,fnames in [(Path('refs/gaia_fields')/ep,['dr2ps1.csv','dust.xml']),
                     (Path('refs/records')/t,['exofop.json','exofop.html.gz','toi.csv','ps.csv'])]:
        for f in fnames:
            v=(b/f).read_bytes()
            m=(b/(f+'.meta')).read_bytes()
            payload=gzip.decompress(v) if f.endswith('.gz') else v
            assert hashlib.sha256(payload).hexdigest()==json.loads(m)['sha256']
            freeze(out/f,v);freeze(out/(f+'.meta'),m)
def study(ep,t,gid,tm,P,r0,n=131072):
    src=ROOT/'provenance/fields'/('spec'+ep)
    out=ROOT/'reports'/('spec'+ep)
    ref=pd.read_csv(DATA/'field.csv',dtype={'epic':str,'gaia3':str}).set_index('epic').loc[ep]
    pos=pd.read_csv(DATA/'nominees.csv',dtype={'epic':str,'Gaia':str}).set_index('epic').loc[ep]
    assert ref.gaia3==gid==pos.Gaia and ref.quality and str(pos.tid)==t
    for x in src.glob('*.meta'):
        p=x.with_suffix('')
        v=p.read_bytes();b=gzip.decompress(v) if p.suffix=='.gz'else v
        assert json.loads(x.read_bytes())['sha256']==hashlib.sha256(b).hexdigest()
    a=json.loads((src/'exofop.json').read_bytes())
    assert all(z in a['basic_info']['star_names'] for z in (t,gid,tm,ep))
    assert not any(a.get(k) for k in ('planet_parameters','tois','ctois'))
    ir={r['band']:(float(r['value']),float(r['value_e'])) for r in a['magnitudes'] if r['band'] in ('J','K')}
    ps=pd.read_csv(src/'dr2ps1.csv')
    d=3600*np.hypot((ps.raMean-pos.ra16)*np.cos(np.deg2rad(pos.dec16)),ps.decMean-pos.dec16)
    ok=(d<1.6)&(ps.nDetections>=10)&(ps.rMeanPSFMagErr>0)&(ps.rMeanPSFMag>0)
    assert ok.sum()==1
    mag=ps[ok].iloc[0]
    av=3.1*float(ET.parse(src/'dust.xml').find('.//meanValueSandF').text.split()[0])
    rng=np.random.default_rng(82416+int(ep))
    z=rng.normal(size=(9,n))
    frac=rng.uniform(size=n)
    table=[]
    for label,ext,dr in [('clear',0,0),('bracket',frac*av,0),('full',av,0),('blue',frac*av,-.12),('red',frac*av,.12)]:
        # Extra 35 microarcsec zero-point uncertainty in DR3.
        par=ref.plx+z[0]*np.hypot(.035,ref.eplx)
        dm=5*np.log10(100/par)
        j=ir['J'][0]+z[1]*ir['J'][1]-.282*ext
        k=ir['K'][0]+z[2]*ir['K'][1]-.112*ext
        r=mag.rMeanPSFMag+z[3]*max(.08,mag.rMeanPSFMagErr)-.84*ext+dr
        mk=k-dm
        m=10**np.polynomial.polynomial.polyval(mk-7.5,[-.642,-.208,-8.43e-4,.00787,.000142,-.000213])*(1+.022*z[4])
        R=(1.9515-.352*mk+.0168*mk**2)*(1+.029*z[5])
        bj=np.polynomial.polynomial.polyval(r-j,[.8790,.5068,-.07791,.004338])+.030*z[6]
        bk=np.polynomial.polynomial.polyval(r-j,[1.719,.5236,-.09085,.006735])+.045*z[7]
        for band,bol in [('J',j+bj),('K',k+bk)]:
            L=10**(-.4*(bol-dm-4.74))
            T=5772*(L/R**2)**.25
            rv,rg,mg,em=hz_bound(T)
            au=(m*(P/365.2568983)**2)**(1/3)
            S=L/au**2
            row=dict(epic=ep,case=label,band=band,period=P,
                     optimistic=np.mean((S<rv)&(S>em)),conservative=np.mean((S<rg)&(S>mg)))
            for k0,x in dict(MK=mk,M=m,R=R,L=L,T=T,semimajor=au,flux=S,inner=rv,
                             flux_ratio=S/rv,inner_period=365.2568983*(L/rv)**.75/m**.5,
                             radius_scale=R*r0/pos.r).items():
                row.update({k0+s:v for s,v in zip(('_16','','_84'),np.percentile(x,[16,50,84]))})
            table.append(row)
    q=pd.DataFrame(table)
    freeze(out/'photometric_scale.csv',q.to_csv(index=False,float_format='%.9g').encode())
    freeze(out/'star.json',js(dict(epic=ep,gaia=gid,tic=t,r_mean=mag.rMeanPSFMag,
        sep_ps1=float(d[ok].iloc[0]),av_column=av,ir=ir,parallax=ref.plx,parallax_err=ref.eplx,
        sources={p.name:H(p)for p in sorted(src.iterdir())},
        other={f:H(DATA/f)for f in ['field.csv','nominees.csv']},
        program=H(Path(__file__)),draws=n)))
    print(ep,q[q['case']=='bracket']['band M R L T flux inner optimistic conservative radius_scale'.split()].round(5).to_string(index=False))
if __name__=='__main__':
    assert __debug__
    for row in RUN:
        if '--stage'in sys.argv:stash(*row[:2])
        study(*row)
