"""Check radius, instellation and absolute luminosity on independent temperature scales.

Static archive inputs, clock and empirical model errors are explicitly separated.
The eight-event transit fit is conditional on a main sequence single host.
"""
from epic211_physics import *
from epic211_rv import checked
from epic211_pull import get
import xml.etree.ElementTree as ET
STATIC=TOP/'provenance/fields/epic211904757'
def acquire():
    get('sed/sdss_r.vot','https://svo2.cab.inta-csic.es/theory/fps/fps.php',{'ID':'SLOAN/SDSS.r'})
    get('sed/apass.vot','https://vizier.cfa.harvard.edu/viz-bin/votable',{'-source':'II/336/apass9,II/336/apass9pos,II/349/ps1,II/363/unwise','-c':f'{RA} {DEC}','-c.rs':'4','-out.max':'5','-out.all':''})
def vot(file):
    for tab in ET.parse(checked(file)).findall('.//{*}TABLE'):
        fields=[x.get('name') for x in tab.findall('{*}FIELD')]
        recs=[dict(zip(fields,[j.text for j in tr]))for tr in tab.findall('.//{*}TR')]
        if recs:yield tab.get('name'),pd.DataFrame(recs)
def luminosity():
    for p in STATIC.glob('*.meta'):assert json.loads(p.read_bytes())['sha256']==sha(p.with_suffix(''))
    gaia=pd.read_csv(STATIC/'sources.csv',dtype={'source_id':str}).set_index('source_id').loc[GID]
    two=pd.read_csv(STATIC/'twomass.csv').iloc[0]
    assert two['2MASS']=='08403514+1847490' and two.Qflg=='AAA'and two.Cflg=='000'
    assert np.isclose(K0,two.Kmag-5*np.log10(100./(gaia.parallax-gaia.tentative_parallax_bias)))
    a=dict(vot('sed/apass.vot'))['II/336/apass9'].iloc[0]
    rpass=next(vot('sed/sdss_r.vot'))[1].astype(float)
    xp=json.loads(checked('asassn/gaia.json').read_bytes())['xp_mean']
    assert xp['unit']=='W m-2 nm-1'
    start,step,n=xp['wavelength_nm']
    wave=start+np.arange(n)*step
    f=np.asarray(xp['flux'])
    assert len(f)==n and 330<=start<400 and wave[-1]>950
    tp=np.interp(wave,rpass.Wavelength/10.,rpass.Transmission,left=0,right=0)
    # Photon-counting AB response to the compact 4 nm XP sampling.
    ab=np.trapezoid(tp*f*wave,wave)/np.trapezoid(tp*2.99792458e17/wave,wave)
    rx=-2.5*np.log10(ab/3.631e-23)
    rv=float(a["r'mag"])
    lrs=next(vot('lamost/cone.vot'))[1]
    mstar,rad=mann(K0)
    assert set(lrs.obsid)=={'627806052','714406052','980002189','995602189'}
    temp=lrs.teff.astype(float).values
    d=pd.read_csv(checked('esa/ap_xp.csv')).iloc[0]
    result=dict(r_xp_ab=rx,r_apass=rv,r_apass_error=float(a["e_r'mag"]),gaia_xp_integrated_wm2=np.trapezoid(f,wave),
        absolute_ks=float(K0),K_mass_solar=mstar,K_radius_solar=rad,lamost_lrs_teff=temp.tolist(),
        lamost_lrs_mh=lrs.m_h.astype(float).tolist(),parallax_raw=gaia.parallax,gaia_bias=gaia.tentative_parallax_bias,
        gaia_dr4_flame=dict(teff=d.teff_gspphot,radius=d.radius_flame,mass=d.mass_flame,lum=d.lum_flame,
            ag=d.ag_gspphot,quality=int(d.flags_flame),flux=d.lum_flame/semimajor(d.mass_flame,PER)**2))
    rng=np.random.default_rng(211904757)
    rows=[]
    def export(scenario,item,y):
        pct=np.percentile(y,[2.5,16.,50.,84.,97.5])
        rows.append([scenario,item,*pct,np.mean(y),np.std(y)])
    for scenario,r0,sigma_r,correction,ext in [
            ('XP_r',rx,.040,True,0.),('APASS_r',rv,max(.04,result['r_apass_error']),True,0.),
            ('raw_parallax',rx,.04,False,0.),('Av_0p10',rx,.04,True,.10),('Av_0p65',rx,.04,True,.65)]:
        # A_v cases are sensitivity points, not estimates of the dust column.
        size=50000
        z=rng.normal(size=(9,size))
        plx=gaia.parallax-correction*gaia.tentative_parallax_bias+np.hypot(gaia.parallax_error,.035)*z[0]
        dm=5.*np.log10(100./plx)
        j=two.Jmag+two.e_Jmag*z[1]-.282*ext
        r=r0+sigma_r*z[2]-.84*ext
        k=two.Kmag+two.e_Kmag*z[3]-.112*ext
        m,R=mann(k-dm)
        m*=1.+S_M*z[4];R*=1.+S_R*z[5]
        a=semimajor(m,PER)
        X=r-j
        bc=np.polynomial.polynomial.polyval(X,[.8790,.5068,-.07791,.004338])+.030*z[6]
        bck=np.polynomial.polynomial.polyval(X,[1.719,.5236,-.09085,.006735])+.045*z[7]
        L=10.**(-.4*(j+bc-dm-4.74))
        Lk=10.**(-.4*(k+bck-dm-4.74))
        t=5772.*(L/R**2)**.25
        teff=3500.+80.*z[8]
        Rsb=np.sqrt(L)/(teff/5772.)**2
        rv1,rg1,mg1,em1=hz_bound(t)
        inst=L/a**2
        req=R*np.sqrt(2.)*(mann(k-dm+.75257499)[1]/mann(k-dm)[1])
        eqtemp=5772.*(L/req**2)**.25
        values=dict(L_J=L,L_K=Lk,T_bc=t,radius_sb=Rsb,radius_mann=R,mass=m,semimajor=a,flux_J=inst,flux_K=Lk/a**2,
             twin_component_teff_K=eqtemp,recent_venus=rv1,runaway=rg1,maximum=mg1,early_mars=em1,
             optimistic=((inst<rv1)&(inst>em1)).astype(float),conservative=((inst<rg1)&(inst>mg1)).astype(float))
        for k,y in values.items():export(scenario,k,y)
        print(scenario,'T, R, L, S, optimistic, conservative, twin T',[round(float(np.median(y)),4)for y in [t,Rsb,L,inst]],np.mean(values['optimistic']),np.mean(values['conservative']),np.median(eqtemp))
    tab=pd.DataFrame(rows,columns=['variant','quantity','q025','q16','q50','q84','q975','mean','sd'])
    tab.to_csv(OUT/'bolometric.csv',index=False)
    (OUT/'stellar_inputs.json').write_bytes(emit(result))
    print(result)
if __name__=='__main__':
    check();OUT.mkdir(exist_ok=True,parents=True)
    if '--fetch'in sys.argv:acquire()
    luminosity()

