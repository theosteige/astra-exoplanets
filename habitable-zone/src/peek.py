from select_stars import *
d=pd.read_parquet(IDX/'local.parquet').drop_duplicates('tic')
z=pd.read_parquet(OUT/'prior_peaks.parquet')
z=z.merge(d[['tic','rad','tmag','parallax']],on='tic')
z['rp']=np.sqrt(z.ppm.clip(lower=0)*1.e-6)*109.076*z.rad
z['flux']=z.lum/((z.period/365.256)**(4/3)*z.mass**(2/3))
v=z[z.rp.between(.36,2.65)&(z.nevt>=3)&(z.nsec_evt>=2)&(z.dr.between(.38,1.44))&(z.chi<3.5)].copy()
v['priority']=.55*v.z+.45*v.nomax+.18*v.nosec-.26*v.opp-.4*np.maximum(0,v.chi-1)-.55*(v.smin<0)
v=v.sort_values('priority',ascending=False).drop_duplicates(['tic','sign'])
cols='tic period t0 dr tmag rp flux z local nevt nlocal smin smax nomax chi opp nsec2 n_y ntce'.split()
for sign in [1,-1]:print(v[v.sign==sign].head(18 if sign==1 else 4)[cols].round(3).to_string(index=False))
v.to_csv(OUT/'retro_short.csv',index=False)
q=pd.read_csv(OUT/'prior_visits.csv')
print('visit quantiles',q.drop_duplicates(['tic','sign']).groupby('sign').qual.quantile([.5,.9,.95,.99]))
for t in list(v[v.sign==1].tic.head(16)):
    print(t,'has prior',[(a.name,len(list(a.glob(str(int(t))+'*'))))for a in [BASE/'results/short_check',BASE/'data/extra_sectors',BASE/'data/focused',BASE/'data/tpf',BASE/'data/sparse'] if len(list(a.glob(str(int(t))+'*')))])
