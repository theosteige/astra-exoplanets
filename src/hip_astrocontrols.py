"""Local controls to put the Gaia DR4 astrometric and IPD values in context.
Selected by colour, brightness and distance on sky, without non-variable cuts.
"""
from gaia import *
from hip_imaging import SP,PC,source
from scipy.special import expit
def controls():
    field='source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,bp_rp,astrometric_params,astrometric_matched_transits,astrometric_sigma5d_max,astrometric_gof_al,astrometric_excess_noise,ipd_gof_harmonic_amplitude,ipd_gof_harmonic_phase,ipd_frac_multi_peak,ipd_frac_odd_win,ipd_frac_high_gof,ruwe'
    t=source();rc=12.
    q=f"""SELECT TOP 10000 {field} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',26.2092,-18.40145,{rc})) AND phot_g_mean_mag BETWEEN 9.2 AND 10.65 AND bp_rp BETWEEN .45 AND 1.35"""
    a=query(q,'hip_astroctrl12')
    assert len(a)<10000 and (a.source_id.astype(str)==str(t.source_id)).sum()==1
    a=a[a.source_id.astype(str)!=str(t.source_id)].copy()
    a['motion']=np.hypot(a.pmra,a.pmdec)
    rows=[]
    for k,mask in [('all',np.ones(len(a),bool)),('close',(abs(a.phot_g_mean_mag-t.phot_g_mean_mag)<.35)&(abs(a.bp_rp-t.bp_rp)<.24)),('same',a.astrometric_params==int(t.astrometric_params)),('move',a.motion>40.),('clean',(a.ruwe<1.25)&(a.ipd_frac_multi_peak==0))]:
        for z in 'ipd_gof_harmonic_amplitude ipd_frac_high_gof ipd_frac_multi_peak ruwe astrometric_sigma5d_max astrometric_matched_transits'.split():
            x=a[z][mask].dropna()
            if len(x)==0:continue
            rows.append(dict(sel=k,n=len(x),quantity=z,value=t[z],q05=x.quantile(.05),q50=x.median(),q95=x.quantile(.95),frac_ge=(x>=t[z]).mean(),frac_gt=(x>t[z]).mean()))
    tab=pd.DataFrame(rows)
    tab.to_csv(PC/'astro_controls.csv',index=False)
    print('number',len(a),a.astrometric_params.value_counts().to_dict(),flush=True)
    print(tab[tab.sel.isin(['same','close'])].round(4).to_string(index=False))
def longterm():
    def read(label):
        a=[v.split('\t') for v in (SP/(label+'.tsv')).read_text().splitlines() if v.strip() and not v.startswith('#')]
        assert int(a[3][0])==8152
        return dict(zip(a[0],[v.strip() for v in a[3]]))
    h=read('hgca');m=read('pmav')
    assert h['Gaia']==m['GaiaEDR3']==str(source().source_id)
    n=source()
    rows=[]
    for c in ('RA','DE'):
        q=h['pm'+c+'hg'];err=h['e_pm'+c+'hg']
        for label,pm,unc in [('HGCA:Gaia',h['pm'+c],h['e_pm'+c]),('HGCA:Hipparcos',h['pm'+c+'hip'],h['e_pm'+c+'hip']),('DR4',n['pm'+('ra' if c=='RA' else 'dec')],n['pm'+('ra' if c=='RA' else 'dec')+'_error'])]:
            rows.append(dict(case=label,coordinate=c,long=float(q),e_long=float(err),local=float(pm),e_local=float(unc),diff=float(pm)-float(q),formal=np.hypot(float(unc),float(err))))
    tab=pd.DataFrame(rows);tab.to_csv(PC/'longterm.csv',index=False)
    print(tab.round(4).to_string(index=False),'published HGCA chi2',h['chi2'],'Kervella SNR',m['snrPMaH2EG3b'])
if __name__=='__main__':longterm();controls()

