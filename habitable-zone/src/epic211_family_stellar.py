"""Static host constraints for the four K2 screening targets.
No C16 times, mask, or flux input.  The radius proxy uses the measured central
loss as area, before a finite-cadence limb-darkened, diluted geometry fit.
"""
from epic211_physics import TOP, S_M, S_R, BACK, sha, mann, semimajor, hz_bound
import json, gzip, numpy as np, pandas as pd
from xml.etree import ElementTree as ET
def forecast(seed=187504,n=100000,epic=211423671):
    SRC=TOP/f'provenance/fields/epic{epic}'
    OUT=TOP/f'reports/epic{epic}'
    # C5 + C18 shared-mask FCOR depths. Nominal widths scale as depth / Z.
    # Two Praesepe members may have systematic radius offsets.
    gid,two,loss,sigma,period={
        211423671:('602129783262924544','08405682+1159436',1362.028,231.952,35.588857000),
        211642289:('657573550446835712','08400489+1507452',1553.725,326.702,27.172953630),
        211908826:('659698219229186688','08385694+1851293',1860.875,308.827,49.268368250),
        211934092:('661068932271565696','08452663+1914127',3835.879,583.158,35.508336170),
        }[epic]
    depths=(loss,sigma,sigma)
    trial_periods=(period,period/2.)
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
    if epic==211908826:
        sd=pd.read_csv(SRC/'sdss.tsv',comment='#',sep='\t',skipinitialspace=True).iloc[2:]
        sep=np.hypot((sd.RA_ICRS.astype(float)-g.ra)*np.cos(np.deg2rad(g.dec)),sd.DE_ICRS.astype(float)-g.dec)*3600.
        assert len(sd)==4 and np.max(sep)<1.0 and np.ptp(sd.rmag.astype(float))<.01
        rmag=dict(value=np.median(sd.rmag.astype(float)),value_e=.04)
    else:rmag=[e for e in exo['magnitudes'] if e['band']=='r'][0]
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
    for ep in [211423671,211642289,211908826,211934092]:forecast(epic=ep)

