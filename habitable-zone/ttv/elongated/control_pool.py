from longbaseline import *
def controls():
 g=records()
 a=readcat('koi.csv.gz')
 k=g[(g.known>0)&(~g.identical)&(g.hard>128.)&(g.old>128.)&(g.RUWE<1.26)&g.Ncomp.fillna(0).eq(0)&(g.GOF>.025)&(g.E_Rad/g.Rad<.14)&(g.nq>=5)&(g.dutycycle>.45)]
 t=a[(a.koi_disposition=='CONFIRMED')&(a.koi_prad<=3.95)&(a.koi_period>=36)&(a.koi_model_snr>=12.)]
 c=t.merge(k,left_on='kepid',right_on='KIC')
 c['expected']=c.available/c.koi_period
 c=c[(c.expected>=4.)&c.koi_depth.gt(0)].sort_values('koi_period',ascending=False)
 print(len(c));print(c[['KIC','kepler_name','koi_period','koi_prad','koi_model_snr','expected','nq','RUWE','old']].head(32).round(2).to_string(index=False))
 fields='KIC ra dec kepmag Teff Rad Mass lum Dist GOF E_Rad RUWE Ncomp tce koi known last st_quarters nq dutycycle dataspan available prv prg pmg pem dr25 P events hours z1 ptransit hard old peer kepoi_name kepler_name koi_period koi_time0bk koi_duration koi_prad koi_depth koi_model_snr'.split()
 c[fields].to_csv(D/'potential_controls.csv',index=False)
if __name__=='__main__':controls()
