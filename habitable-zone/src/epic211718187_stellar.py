"""Static host constraints for the two prospective K2 test systems.
No C16 times, mask, or flux input.  The radius proxy uses the measured central
loss as area, before a finite-cadence limb-darkened, diluted geometry fit.
"""
from epic211_physics import TOP, S_M, S_R, BACK, sha, mann, semimajor, hz_bound
import json, gzip, numpy as np, pandas as pd
from xml.etree import ElementTree as ET
def forecast(seed=187504,n=100000,epic=211718187):
    SRC=TOP/f'provenance/fields/epic{epic}'
    OUT=TOP/f'reports/epic{epic}'
    if epic==211718187:
        gid,two='610656186698542336','08565583+1609374'
        depths=(1396.,210.,227.)
        trial_periods=(43.877733,43.877733/2)
    elif epic==211410771:
        gid,two='602102879587825536','08400985+1148136'
        depths=(332.38297117795,78.,78.)
        trial_periods=(35.215047211843,)
    else:raise ValueError(epic)
    for f in SRC.glob("*.meta"):
        payload=f.with_suffix('')
        known=json.loads(f.read_bytes())['sha256']
        if sha(payload)!=known:
            import hashlib
            assert payload.suffix=='.gz' and hashlib.sha256(gzip.decompress(payload.read_bytes())).hexdigest()==known
    g=pd.read_csv(SRC/'sources.csv',dtype={'source_id':str}).set_index('source_id').loc[gid]
    jhk=pd.read_csv(SRC/'2mass.tsv',comment='#',sep='\t',dtype=str)
    jhk=jhk[jhk['2MASS'].str.strip().eq(two)].iloc[0]
    assert jhk.Qflg=='AAA'
    exo=json.loads((SRC/'exofop.json').read_bytes())
    rmag=[e for e in exo['magnitudes'] if e['band']=='r'][0]
    av=3.1*float(ET.parse(SRC/'dust.xml').find('.//meanValueSandF').text.split()[0])
    rng=np.random.default_rng(seed)
    z=rng.normal(size=(9,n))
    frac=rng.uniform(size=n)
    tab=[]
    for correction,ext,label in [(1,av*frac,'bracket'),(1,0.,'clear'),(1,av,'full_column'),(0,av*frac,'raw_parallax'),(1,0.12,'extra_dust')]:
        plx=g.parallax-correction*g.tentative_parallax_bias+np.hypot(g.parallax_error,.035)*z[0]
        dm=5.*np.log10(100./plx)
        j=float(jhk.Jmag)+float(jhk.e_Jmag)*z[1]-.282*ext
        k=float(jhk.Kmag)+float(jhk.e_Kmag)*z[2]-.112*ext
        r=float(rmag['value'])+max(.04,float(rmag['value_e']))*z[3]-.84*ext
        m,R=mann(k-dm)
        m*=1.+S_M*z[4]
        R*=1.+S_R*z[5]
        Jbc=np.polynomial.polynomial.polyval(r-j,[.8790,.5068,-.07791,.004338])+.030*z[6]
        Kbc=np.polynomial.polynomial.polyval(r-j,[1.719,.5236,-.09085,.006735])+.045*z[7]
        L=10.**(-.4*(j+Jbc-dm-4.74))
        Lk=10.**(-.4*(k+Kbc-dm-4.74))
        trial=((depths[0]+np.where(z[8]>0,depths[2],depths[1])*z[8])*1.e-6).clip(min=0.)**.5*R*BACK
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
                         P_mg=periods(mg),P_em=periods(em),area_radius_proxy=trial).items():
                    row.update({name+suffix:v for suffix,v in zip(['_16','','_84'],np.percentile(y,[16,50,84]))})
                row.update(optimistic=np.mean((S<rv)&(S>em)),conservative=np.mean((S<rg)&(S>mg)))
                tab.append(row)
    out=pd.DataFrame(tab)
    out.to_csv(OUT/'host_forecast.csv',index=False,float_format='%.9g')
    print(out[out.bc=='J'][['case','period','insolation','optimistic','conservative']].round(4).to_string(index=False))
    print(out.iloc[0][['mass','radius','luminosity','teff','au','area_radius_proxy','P_rv','P_rg','P_mg','P_em']])
if __name__=='__main__':
    import sys
    forecast(epic=int(sys.argv[1]) if len(sys.argv)>1 else 211718187)

