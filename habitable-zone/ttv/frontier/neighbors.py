"""DR4 cones about already published KIC sky coordinates. No epochs."""
from color_catalog import *
from controls import CONTROLS
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
def units():
 m=pd.read_csv(Z/'gaia.csv.gz',dtype={'GaiaDR3':str,'TIC':str,'st_quarters':str}).copy()
 m['short']=m.usable&m.fresh&(m.nq<8)&(m.det16>=10)&(m.dutycycle*m.dataspan/m.rg>8)
 m['cal']=(m.nknown>0)&~m.fp&(m['T']<4400.)&(m.nq>=7)
 return m[m.core|m.KIC.isin(CONTROLS)].copy().sort_values(['core','short','cal','priority','KIC'],ascending=[False,False,False,False,True]).reset_index(drop=True)
def getcones(q):
 metadata.P=Z/'cone';metadata.P.mkdir(exist_ok=True)
 where=' OR '.join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x._RA3:.6f},{x._DE3:.6f},0.0057))"for _,x in q.iterrows())
 fields='source_id,ref_epoch,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff,ruwe,ipd_frac_multi_peak,phot_variable_flag,phot_variable_best_class'
 sql=f"SELECT TOP 6000 {fields} FROM gaiadr4.gaia_source WHERE {where}"
 h=sha(sql.encode())[:16]
 b=fetch(h+'.csv',TAP,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
 if not b or b.lstrip().startswith(b'<'):return None
 d=pd.read_csv(io.BytesIO(b),dtype={'source_id':str})
 assert set(d.columns)==set(fields.split(','))and len(d)<6000
 return d,h
def run(begin=0,end=None):
 a=units();print('target count',len(a),flush=True)
 v=[]
 for i in range(begin,len(a)if end is None else min(end,len(a)),16):
  q=a.iloc[i:i+16]
  z=getcones(q)
  if z is None:continue
  d,h=z
  print('batch',i,len(d),h,flush=True)
  for _,x in q.iterrows():
   sep=2*np.arcsin(np.linalg.norm(xyz(d.ra,d.dec)-xyz([x._RA3],[x._DE3]),axis=1)*.5)*206264.806
   g=d.loc[sep<=20.].copy()
   if len(g)==0:continue
   g['sep']=sep[sep<=20.]
   g['pm_offset']=np.hypot(g.pmra,g.pmdec)*(2016.-g.ref_epoch).abs()/1000.
   g['rank']=(g.sep/(.2+g.pm_offset.fillna(.1)))**2+((g.phot_g_mean_mag-x.Gmag)/.17).fillna(12.)**2
   u=g.loc[g['rank'].idxmin()]
   g['dist']=np.hypot((g.ra-u.ra)*np.cos(np.radians(u.dec)),g.dec-u.dec)*3600.
   n=g[g.source_id!=u.source_id].copy().sort_values('dist')
   n['dG']=n.phot_g_mean_mag-u.phot_g_mean_mag
   n['flux']=10**(-.4*n.dG)
   star=dict(KIC=x.KIC,cone=h,dr4=u.source_id,center_arcsec=u.sep,Gnew=u.phot_g_mean_mag,delta_G=u.phot_g_mean_mag-x.Gmag,Teff4=u.teff,parallax4=u.parallax,ruwe4=u.ruwe,multi4=u.ipd_frac_multi_peak,class4=u.phot_variable_best_class,pm_offset=u.pm_offset,score4=u['rank'],neighbors20=len(n),nearest4=n.dist.min()if len(n)else 99.,brightest4=n.loc[n.dist<4.,'dG'].min(),brightest8=n.loc[n.dist<8.,'dG'].min(),brightest12=n.loc[n.dist<12.,'dG'].min(),brightest20=n.dG.min(),fraction4=n.loc[n.dist<4.,'flux'].sum(),fraction8=n.loc[n.dist<8.,'flux'].sum(),fraction12=n.loc[n.dist<12.,'flux'].sum(),unknown8=sum(n.phot_g_mean_mag.isna()&(n.dist<8.)),rare=','.join(sorted(n.phot_variable_best_class.dropna().astype(str).unique())))
   v.append(star)
 if v:
  out=a.merge(pd.DataFrame(v),on='KIC',how='left',validate='1:1')
  out.to_csv(Z/'neighbors.csv.gz',index=False,compression={'method':'gzip','mtime':0})
  print('extracted',len(v),len(a))
if __name__=='__main__':run(*map(int,sys.argv[1:]))
