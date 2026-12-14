"""Post hoc variability diagnostic on the nine opened stars only. Does not change promotion."""
from tr_archive import *
from astropy.timeseries import LombScargle
MEAS='3b287dbb3cd4c3515921483891c580ecf7db8bfedee82590be6ed0bbab8fb0be'
def variability(dest):
    peaks=[t for t in read(dest/'peaks.csv')if t['kind']=='vetted'];rows=[]
    for i,obs in authenticated_keys(MEAS):
        t=np.array([num(x['Time'])for x in obs]);y=np.array([num(x['dlc'])for x in obs])
        flux=np.zeros_like(t)
        for day in np.unique(np.floor(t)):
            idx=np.floor(t)==day;flux[idx]=y[idx]/np.nanmedian(y[idx])-1.
        ok=np.isfinite(flux);flux=flux[ok];t=t[ok];flux=np.clip(flux,-.10,.10)
        df=1./(5.*np.ptp(t));freq=np.arange(1.,20.,df)
        ls=LombScargle(t,flux);power=ls.power(freq,method='fast',assume_regular_frequency=True);win=np.argmax(power)
        model=ls.model(t,float(freq[win]));phase=ls.model_parameters(float(freq[win]))
        byday=defaultdict(dict)
        for x in peaks:
            if int(x['number'])==i and num(x['score'])>=6.:byday[x['day']][x['sign']]=num(x['hjd'])
        gaps=[abs(v['1']-v['-1'])*24 for v in byday.values()if '1'in v and '-1'in v]
        row=dict(number=i,n=len(t),period_hr=24./freq[win],power=power[win],semiamp_ppm=np.linalg.norm(phase[1:])*1.e6,base_rms_ppm=1.e6*np.std(flux),residual_rms_ppm=1.e6*np.std(flux-model),n_both=len(gaps),median_gap=np.median(gaps)if gaps else '')
        rows.append(row)
    write(dest/'rotation.csv',rows)
    print([(r['number'],round(r['period_hr'],5),round(r['power'],4),r['n_both'])for r in rows])
if __name__=='__main__':variability(R/'result')
