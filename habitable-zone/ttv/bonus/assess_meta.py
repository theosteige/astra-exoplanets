"""Metadata-only sensitivity study for unobserved secondary targets. Run from ttv."""
from pathlib import Path
import sys,csv,json,hashlib,os,gzip
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
sys.path.insert(0,str(D.parent/'frontier'))
import census,census3
from census import readcat,hz,xyz,load,digest
from scipy.spatial import cKDTree
from astropy.io import fits
import numpy as np,pandas as pd
def combined():
 sets=[]
 for tag in ['background','apex']:
  z=pd.read_csv(D/f'{tag}_astro.csv',dtype={'source_id':str})
  if tag=='background':
   o=pd.read_csv(D/'early.csv.gz',dtype={'gaia':str,'psf_avail':str,'psf_fraction_flag':str,'mask':str})
   o=o[['gaia','k','donor','ks_sep','donor_kp','donor_delta','mask','nq','pfrac','crowd','is_m','file_name','pertrati','pertstd']].rename(columns={'gaia':'source_id','k':'KIC'})
  else:
   a=pd.read_csv(D/'apex_red.csv')
   a['source_id']=a.Gaia_ID.str.split().str[-1];a['donor']=-1;a['pfrac']=.80
   o=a[['source_id','KIC','Kmag','donor','pfrac']].merge(pd.read_csv(D/'apex_quarters.csv',dtype={'source_id':str,'mask':str}),on='source_id',validate='1:1')
  v=z.merge(o,on='source_id',validate='1:1')
  assert len(v)==len(z);v['survey']=tag
  sets.append(v)
 a=pd.concat(sets,ignore_index=True)
 a['g']=a.phot_g_mean_mag;a['color']=a.phot_bp_mean_mag-a.phot_rp_mean_mag
 a['mg']=a.g-10.+5.*np.log10(a.parallax.where(a.parallax>0.));a['gr']=a.g-a.phot_rp_mean_mag;a['p_sn']=a.parallax/a.parallax_error
 a['tmag']=a.g-.00522555*a.color**3+.0891337*a.color**2-.633923*a.color+.0324473
 return a
def separation(tree,q):
 return 2.*np.arcsin(tree.query(q)[0]*.5)*206264.806
def guards(a,ks):
 # Reapply prior exclusions to each star and the primary that supplies its pixels.
 src=ks.set_index('kepid')
 p=a[['ra','dec','KIC']].copy()
 donor=pd.DataFrame(dict(ra=a.donor.map(src.ra),dec=a.donor.map(src.dec),KIC=a.donor))
 donor[['ra','dec']]=donor[['ra','dec']].fillna(a[['ra','dec']])
 p=pd.concat([p,donor],ignore_index=True);n=len(a);q=xyz(p.ra,p.dec)
 census.P=D;census.guards(p)
 def add(df,tag,r='ra',d='dec'):
  v=df[[r,d]].dropna()
  p[tag]=np.minimum(p.get(tag,np.inf),separation(cKDTree(xyz(v[r],v[d])),q))
 added=load(D/'guards.json')
 for key in ['frontier/roster.csv','sample.csv','singles/roster.csv','../outer/north/guard_priority.csv','../rv_south/catalog/eso_p3_mdwarf_sample.csv','../k2/design/precision/sample.csv','../k2/design/coherent/sample.csv','../k2/design/optics/analog.csv','../k2/findings/isolated/212621588/test_design/analog.csv']:
  t='frontier'if key.startswith('frontier')else('timing'if not key.startswith('..')else'other')
  r,d=('ra_deg','dec_deg')if 'rv_south'in key else('ra','dec')
  z=pd.read_csv(key,usecols=[r,d]);add(z,t,r,d)
  added[key]=dict(sha256=digest(key),rows=len(z),tag=t)
 (D/'guards.json').write_text(json.dumps(added,indent=1)+'\n')
 koi=readcat('koi.csv.gz');tce=readcat('tce.csv.gz');pub=readcat('ps.csv.gz');add(pub,'published')
 add(ks[ks.kepid.isin(koi.kepid)],'koi');add(ks[ks.kepid.isin(tce.kepid)],'tce')
 for tag in ['tess','tess_only','kepler','other','frontier','timing','published','koi','tce']:
  a['to_'+tag]=np.minimum(p[tag].values[:n],p[tag].values[n:])
 a['reused_id']=p.old_kic.values[:n]|p.old_kic.values[n:]
 a['prior_distance']=a[['to_kepler','to_frontier','to_timing','to_tess','to_tess_only','to_other']].min(axis=1)
 a['fresh']=(a.to_timing>190.)&(a.to_kepler>120.)&(a.to_frontier>120.)&(a.to_tess>315.)&(a.to_tess_only>315.)&(a.to_other>315.)&~a.reused_id
 a['no_known']=(a.to_koi>80.)&(a.to_published>80.)&(a.to_tce>30.)&~a.KIC.isin(ks.kepid)
 a['closest_primary']=separation(cKDTree(xyz(ks.ra,ks.dec)),xyz(a.ra,a.dec))
def field(a):
 with np.load(D/'sky.npz')as d:
  x,y,g=d['ra'],d['dec'],d['G']
 with fits.open(D/'apex.fits',memmap=False)as h:
  t=h[1].data;x=np.r_[x,t['ra']];y=np.r_[y,t['dec']];g=np.r_[g,t['phot_g_mean_mag']]
 xyz0=xyz(x,y);q=xyz(a.ra,a.dec)
 tree=cKDTree(xyz0)
 obs=[]
 for i,neighbors in enumerate(tree.query_ball_point(q,45./206264.806)):
  ids=np.asarray(neighbors)
  rho=2.*np.arcsin(np.linalg.norm(xyz0[ids]-q[i],axis=1)/2.)*206264.806
  # Ignore the target itself, accounting for duplicate rows in the two catalogs.
  good=(rho>.32)&np.isfinite(g[ids])
  flux=10.**(-.4*(g[ids[good]]-a.g.iloc[i]));d=rho[good]
  weights=np.exp(-.5*(d/3.6)**2)+.0025*np.exp(-.5*(d/10.)**2)
  v=dict(nearest=float(np.min(d,initial=60.)),matched=int(sum(rho<=.32)),k_bg=float(np.sum(weights*flux)),
   tess_bg=float(np.sum(np.exp(-.5*(d/18.)**2)*flux)))
  for radius in [4,8,12,25,40]:
   v[f'frac{radius}']=float(np.sum(flux[d<radius]))
   v[f'dmb{radius}']=-2.5*np.log10(float(np.max(flux[d<radius],initial=1.e-30)))
  obs.append(v)
 for k in obs[0]:a[k]=[t[k]for t in obs]
def stars(a):
 # KIC calibration set. Most targets are farther and fainter. Retain extrapolation flags.
 d=census3.readg();m=readcat('input.tsv.gz');b=readcat('output.tsv.gz')
 g=d.merge(m[['KIC','Ncomp']],on='KIC',validate='1:1').merge(b,on='KIC',validate='1:1')
 g=g[(g.RUWE<1.4)&g.FlBinUnion.eq(0)&g.FlagCMD.eq('Dwarf')&(g.ProbCMD>.7)&(g.plxc>g.e_plxc*10.)&g.Ncomp.fillna(0).eq(0)&g.Teff.between(2600,4650)&g.Rad.between(.07,.82)&(g.GOF>.03)].copy()
 tree=cKDTree(g[['G0MAG','BP-RP0']].values/[.45,.16])
 # Nominal foreground attenuation is small. Vary it explicitly before using any model.
 A=np.minimum(.45,.7/a.parallax.where(a.parallax>0.))
 a['ext']=a.ag_gspphot.fillna(A*.50).clip(0.,A)
 for key,ext in [('std',a.ext),('clear',a.ext*0.),('dust',A)]:
  col=a.color-.52*ext;mg=a.mg-ext
  points=np.c_[mg.fillna(-4),col.fillna(0.)]/[.45,.16]
  dist,ix=tree.query(points,k=12)
  a['distance_'+key]=dist[:,-1]
  for k,w in [('Teff','temperature'),('Rad','radius'),('Mass','mass')]:
   a[w+'_'+key]=np.median(g[k].values[ix],axis=1)
 for k in ['temperature','radius','mass']:a[k]=a[k+'_std']
 a['lum']=a.radius**2*(a.temperature/5772.)**4
 for k,v in zip(['rv','rg','mg_orbit','em'],hz(a.temperature,a.lum,a.mass)):a[k]=v
 a['astrom']=(a.ruwe<1.35)&(a.p_sn>=7.)&(a.ipd_frac_multi_peak<=2)&~a.duplicated_source&(a.non_single_star==0)
 a['cool']=(a.temperature<=4100)&(a.radius<.645)&(a.distance_std<2.6)&(a.color>1.47)&(a.mg>7.6)
 a['late']=(a.temperature<=3900)&(a.radius<=.55)
 print('Calibration stars',len(g),'T/R/M limits',g.Teff.min(),g.Rad.min(),g.Mass.min(),'faint',g.G0MAG.max(),flush=True)
def cdpp(a,ks):
 # Use empirical DR25 aperture scatter, with a magnitude-dependent correction for crowding and incomplete PSF.
 cal=ks[(ks.dutycycle>.65)&(ks.dataspan>800.)&(ks.rrmscdpp03p0>5.)&(ks.kepmag<19.)].copy()
 cal['bin']=np.round(cal.kepmag*4.)/4.
 emp=cal.groupby('bin').rrmscdpp03p0.agg(['count','median',lambda x:x.quantile(.25),lambda x:x.quantile(.75)])
 emp.columns=['N','med','q25','q75'];emp=emp[(emp.N>=45)&(emp.index>10.)].sort_index()
 emp.to_csv(D/'ks_cdpp.csv')
 ref=pd.read_csv(D/'red.csv.gz',usecols=['kic','tpf_org','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','list_M'])
 ref=ref[(ref.kic==ref.tpf_org)&(ref.list_M==1)].merge(ks,on='kic'if 'kic'in ks else None,left_on='kic',right_on='kepid')
 offset=np.nanmedian(ref.kepmag-ref.phot_g_mean_mag);a['kp_est']=a.g+offset
 print('CDPP cal',len(cal),len(ref),'Kp-G',round(offset,4),'faint bin',emp.index.max(),round(emp.med.iloc[-1],1),flush=True)
 for key in ['med','q25','q75']:
  anchor=emp.index.max();v=np.interp(a.kp_est,emp.index,emp[key])
  a['ks_'+key]=v*10.**(.37*np.maximum(0.,a.kp_est-anchor))
 a['extra']=np.sqrt(.8/a.pfrac.clip(.22,.80))*np.sqrt(1.+a.k_bg)
 a['noise3']=1.12*a.ks_med*a.extra
 a['depth1']=1.e6*(.0091577/a.radius)**2
 a['duration']=1.8149*a.radius*(a.rg/a.mass)**(1./3.)
 a['usable_days']=a.nq*78.*.87
 a['unit']=.87*a.depth1/a.noise3*np.sqrt(a.usable_days/a.rg*(a.duration/3.)**.6)
 a['train16']=a.unit*1.6**2*np.sqrt(.65)
 a['test16']=a.unit*1.6**2*np.sqrt(.35)
 a['reach']=np.sqrt(np.maximum(8./(a.unit*np.sqrt(.65)),4./(a.unit*np.sqrt(.35))))
 a['geometry']=.00465047*a.radius/(a.mass*(a.rg/365.256)**2)**(1./3.)
def summarize(a):
 a['separated']=(a.closest_primary>7.)&(a.nearest>3.)&(a.frac8<.25)&(a.k_bg<1.25)
 a['quiet_field']=(a.closest_primary>8.)&(a.nearest>4.)&(a.frac8<.055)&(a.k_bg<.35)&(a.pfrac>=.32)
 a['base']=a.fresh&a.no_known&a.astrom&a.cool&(a.nq>=8)
 a['primary']=a.base&a.separated&(a.reach<=2.5)
 a['good']=a.primary&a.quiet_field&(a.reach<=1.6)
 a['rank']=a.geometry*np.clip(1.6/a.reach,0.,1.)**2/np.sqrt(1.+a.k_bg)
 for typ,x in a.groupby('survey'):
  print(typ,len(x),'fresh',sum(x.fresh),'no_known',sum(x.no_known),'astrom',sum(x.astrom),'cool',sum(x.cool),'base',sum(x.base),flush=True)
  for ident,z in [('base',x[x.base]),('sep',x[x.base&x.separated]),('clean',x[x.base&x.quiet_field]),('primary',x[x.primary]),('good',x[x.good])]:
   print(typ,ident,len(z),sum(z.late),sum(z.g<17.),sum(z.reach<=1.6),sum(z.reach<=2.5),sum(z.radial_velocity.notna()),round(z.geometry.sum(),3),flush=True)
  cols='source_id g pfrac k_bg nearest temperature radius nq rv rg reach tmag'.split()
  print(x[x.primary].sort_values('rank',ascending=False)[cols].head(8).round(3).to_string(index=False),flush=True)
def run():
 a=combined();ks=readcat('ks.csv.gz')
 guards(a,ks);field(a);stars(a);cdpp(a,ks);summarize(a)
 a.to_csv(D/'study.csv.gz',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':run()
