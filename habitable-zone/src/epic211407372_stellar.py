"""Static stellar constraints for the C5 single dip. No later K2 measurements.
Raw DR4 parallax has a 35 microarcsecond additional floor here. Signed offsets
are sensitivity cases, not a specific zero-point calibration. J and K BC are
alternative estimates. The radii are area proxies without limb darkening.
"""
from epic211_physics import TOP, S_M, S_R, BACK, sha, mann, semimajor, hz_bound
import json, gzip, numpy as np, pandas as pd
from xml.etree import ElementTree as ET
def forecast(seed=372418,n=100000,epic=211407372):
    SRC=TOP/f'provenance/fields/epic{epic}'
    OUT=TOP/f'reports/epic{epic}'
    assert epic==211407372
    gid='649234098348072448'
    trial_periods=(28.,30.,35.,40.,45.,55.,63.8252,70.,81.41845,90.,100.,110.,120.,130.,140.)
    for f in SRC.glob("*.meta"):
        payload=f.with_suffix('')
        known=json.loads(f.read_bytes())['sha256']
        if sha(payload)!=known:
            import hashlib
            assert payload.suffix=='.gz' and hashlib.sha256(gzip.decompress(payload.read_bytes())).hexdigest()==known
    g=pd.read_csv(SRC/'gaia.csv',dtype={'source_id':str}).set_index('source_id').loc[gid]
    assert g.epic==epic and g.tid==366399453
    exo=json.loads((SRC/'exofop.json').read_bytes())
    mags={e['band']:e for e in exo['magnitudes']}
    assert float(mags['J']['value'])==g.Jmag and float(mags['K']['value'])==g.Kmag
    rmag=mags['r']
    av=3.1*float(ET.parse(SRC/'dust.xml').find('.//meanValueSandF').text.split()[0])
    rng=np.random.default_rng(seed)
    z=rng.normal(size=(9,n))
    frac=rng.uniform(size=n)
    tab=[]
    for correction,ext,label in [(0,av*frac,'bracket'),(0,0.,'clear'),(0,av,'full_column'),(.035,av*frac,'plus35uas'),(-.035,av*frac,'minus35uas')]:
        plx=g.plx+correction+np.hypot(g.eplx,.035)*z[0]
        dm=5.*np.log10(100./plx)
        j=g.Jmag+float(mags['J']['value_e'])*z[1]-.282*ext
        k=g.Kmag+float(mags['K']['value_e'])*z[2]-.112*ext
        r=float(rmag['value'])+max(.04,float(rmag['value_e']))*z[3]-.84*ext
        m,R=mann(k-dm)
        m*=1.+S_M*z[4]
        R*=1.+S_R*z[5]
        Jbc=np.polynomial.polynomial.polyval(r-j,[.8790,.5068,-.07791,.004338])+.030*z[6]
        Kbc=np.polynomial.polynomial.polyval(r-j,[1.719,.5236,-.09085,.006735])+.045*z[7]
        L=10.**(-.4*(j+Jbc-dm-4.74))
        Lk=10.**(-.4*(k+Kbc-dm-4.74))
        trial=np.sqrt((1756.+280.*z[8]).clip(min=0.)*1.e-6)*R*BACK
        alt=np.sqrt((2183.+238.*z[8]).clip(min=0.)*1.e-6)*R*BACK
        for P in trial_periods:
            a=semimajor(m,P)
            for band,lum in [('J',L),('K',Lk)]:
                T=5772.*(lum/R**2)**.25
                rv,rg,mg,em=hz_bound(T)
                S=lum/a**2
                def periods(bound):return 365.2568983*(lum/bound)**.75/m**.5
                row=dict(case=label,period=P,bc=band)
                for name,y in dict(MK=k-dm,mass=m,radius=R,distance_pc=1000/plx,luminosity=lum,teff=T,au=a,insolation=S,
                         recent_venus=rv,runaway=rg,maximum=mg,early_mars=em,P_rv=periods(rv),P_rg=periods(rg),
                         P_mg=periods(mg),P_em=periods(em),area_radius_proxy=trial,other_area_proxy=alt).items():
                    row.update({name+suffix:v for suffix,v in zip(['_16','','_84'],np.percentile(y,[16,50,84]))})
                row.update(optimistic=np.mean((S<rv)&(S>em)),conservative=np.mean((S<rg)&(S>mg)))
                tab.append(row)
    out=pd.DataFrame(tab)
    out.to_csv(OUT/'host_forecast.csv',index=False,float_format='%.9g')
    print(out.groupby(['case','bc'])[['mass','radius','luminosity','teff','P_rv','P_rg','P_mg','P_em']].first().round(5).to_string())
if __name__=='__main__':forecast()
