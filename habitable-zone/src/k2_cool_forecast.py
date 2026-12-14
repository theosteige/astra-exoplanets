"""Static estimates for the censored C12 star, with independent J and K bolometric corrections.
PS1 r used as a proxy for r with a deliberately broad transform/activity floor.
Fits to previously mentioned C12 discovery measurements only. No timeseries I/O.
"""
import numpy as np,pandas as pd
import json,gzip,hashlib
from pathlib import Path
from xml.etree import ElementTree as ET
from select_stars import hz_bound
ROOT=Path(__file__).resolve().parents[1]
ids={245940514:('2436606380916952704','23283383-1112007'),205961768:('2596630265296144384','22371271-1559139')}
def host(ep,periods,n=100000):
    d=ROOT/'provenance/fields'/f'epic{ep}'
    gid,m=ids[ep]
    for f in d.glob('*.meta'):
        p=f.with_suffix('')
        b=p.read_bytes()
        if p.suffix=='.gz':b=gzip.decompress(b)
        assert hashlib.sha256(b).hexdigest()==json.loads(f.read_bytes())['sha256'],f
    stars=pd.read_csv(d/'sources.csv',dtype={'source_id':str}).set_index('source_id')
    g=stars.loc[gid]
    near=3600*np.hypot((stars.ra-g.ra)*np.cos(np.deg2rad(g.dec)),stars.dec-g.dec)
    print(ep,'G, RUWE, nearest sep and delta G',g.phot_g_mean_mag,g.ruwe,near[near>0].min(),stars.loc[near[near>0].idxmin()].phot_g_mean_mag-g.phot_g_mean_mag)
    t=pd.read_csv(d/'2mass.tsv',comment='#',sep='\t',dtype=str)
    ir=t[t['2MASS'].str.strip().eq(m)].iloc[0]
    assert ir.Qflg=='AAA'
    h=pd.read_csv(d/'dr2ps1.csv')
    sep=3600*np.hypot((h.raMean-g.ra)*np.cos(np.deg2rad(g.dec)),h.decMean-g.dec)
    ps=h[(sep<1.6)&(h.nDetections>=10)&(h.rMeanPSFMagErr>0)]
    assert len(ps)==1
    r0=ps.iloc[0].rMeanPSFMag
    av=3.1*float(ET.parse(d/'dust.xml').find('.//meanValueSandF').text.split()[0])
    rng=np.random.default_rng(451958+ep)
    z=rng.normal(size=(10,n))
    colors=av*rng.random(n)
    cases=[('bracket',colors,1,0),('clear',0,1,0),('full',av,1,0),('raw',colors,0,0),('blue_r',colors,1,-.12),('red_r',colors,1,.12)]
    rows=[]
    for case,ext,bias,dr in cases:
        plx=g.parallax-bias*g.tentative_parallax_bias+np.hypot(g.parallax_error,.035)*z[0]
        dm=5*np.log10(100./plx)
        j=float(ir.Jmag)+float(ir.e_Jmag)*z[1]-.282*ext
        k=float(ir.Kmag)+float(ir.e_Kmag)*z[2]-.112*ext
        r=r0+.080*z[3]+dr-.84*ext
        mk=k-dm
        mass=10.**np.polynomial.polynomial.polyval(mk-7.5,[-.642,-.208,-8.43e-4,.00787,.000142,-.000213])*(1+.022*z[4])
        rad=(1.9515-.352*mk+.0168*mk**2)*(1+.029*z[5])
        bj=np.polynomial.polynomial.polyval(r-j,[.8790,.5068,-.07791,.004338])+.030*z[6]
        bk=np.polynomial.polynomial.polyval(r-j,[1.719,.5236,-.09085,.006735])+.045*z[7]
        for bc,bol in [('J',j+bj),('K',k+bk)]:
            lum=10**(-.4*(bol-dm-4.74))
            t=5772.*(lum/rad**2)**.25
            rv,rg,mg,em=hz_bound(t)
            def P(bound):return 365.2568983*(lum/bound)**.75/mass**.5
            for period in periods:
                a=(mass*(period/365.2568983)**2)**(1/3)
                S=lum/a**2
                # Partial, equal-noise or phase-dependent K2 events must not be combined as independent radius constraints.
                extfields={}
                if ep==245940514:
                    for what,loss,sig in [('all3',3250,430),('outer2',3998,510),('middle',1338,807)]:
                        extfields['area_'+what]=rad*(695700./6378.1)*np.sqrt(np.maximum(loss+sig*z[8],0)*1.e-6)
                row=dict(star=ep,case=case,band=bc,period=period,optimistic=np.mean((S<rv)&(S>em)),conservative=np.mean((S<rg)&(S>mg)))
                for label,val in dict(MK=mk,M=mass,R=rad,L=lum,T=t,a=a,flux=S,P_rv=P(rv),P_rg=P(rg),P_mg=P(mg),P_em=P(em),**extfields).items():
                    row.update({label+suffix:u for suffix,u in zip(('_16','','_84'),np.percentile(val,[16,50,84]))})
                rows.append(row)
    f=pd.DataFrame(rows)
    f.to_csv(ROOT/'reports'/f'epic{ep}'/'colors.csv',index=False,float_format='%.10g')
    print(f[f.case.eq('bracket')][['band','period','M','R','T','L','P_rv','P_rg','P_mg','P_em','flux','optimistic','conservative']+list(extfields)].round(5).to_string(index=False))
if __name__=='__main__':
    host(245940514,[15.72118,20.96157,31.44236,62.88472])
    host(205961768,[8.10194835,11.54942123,32.40716430])

