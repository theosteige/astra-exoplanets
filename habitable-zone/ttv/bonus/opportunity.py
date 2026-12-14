"""Instrument footprints and stellar estimates from public catalogs only."""
from assess_meta import *
import astropy.units as u
from astropy.coordinates import SkyCoord
sys.path.append(str(D.parent.parent/'ffi'))
from cohort import positions
def recalc():
 a=pd.read_csv(D/'study.csv.gz',dtype={'source_id':str,'mask':str})
 b=pd.read_csv(D/'modern.csv',dtype={'source_id':str,'dr4':str})
 c=pd.read_csv(D/'modern/ap.csv',dtype={'source_id':str}).rename(columns={'source_id':'dr4'})
 d=a[a.base&a.separated&(a.reach<=3.2)].merge(b,on='source_id',validate='1:1').merge(c,on='dr4',validate='1:1',suffixes=('3','')).copy()
 assert len(d)==85
 for source in ['gaia_exoplanet_candidates','vari_eclipsing_binary','vari_planetary_transit']:
  # Every queried row is checked for a matching Gaia catalog alert.
  paths=list((D/'modern').glob(source+'*.csv'));ids=set();checked=set()
  for p in paths:
   ids.update(pd.read_csv(p,dtype={'source_id':str}).source_id)
   ids0=load(p.with_suffix('.meta.json'))['sql'].split(' IN (')[1][:-1].split(',')
   checked.update(ids0)
  assert set(' '.join(d.near_ids).split())==checked
  d[source]=[bool(ids&set(v.split()))for v in d.near_ids]
 d['R']=d[['radius_gspphot','radius_flame']].median(axis=1).fillna(d.radius)
 d['M']=d[['mass_gspphot','mass_flame']].median(axis=1).fillna(d.mass)
 d['Te']=d.teff_gspphot.fillna(d.teff4).fillna(d.temperature)
 d['L']=d.R**2*(d.Te/5772.)**4
 for k,v in zip(['venus','greenhouse','maxgreen','mars'],hz(d.Te,d.L,d.M)):d[k]=v
 d['nomdur']=1.8149*d.R*(d.greenhouse/d.M)**(1./3.)
 d['geo']=.00465047*d.R/(d.M*(d.greenhouse/365.256)**2)**(1./3.)
 d['variance']=np.sqrt(.8/d.pfrac.clip(.20,.8))*np.sqrt(1.+d.f_weighted)
 d['cdpp3']=1.12*d.ks_med*d.variance
 d['z1']=.87e6*(.0091577/d.R)**2/d.cdpp3*np.sqrt(d.usable_days/d.greenhouse*(d.nomdur/3.)**.6)
 d['Rlim']=np.sqrt(8./(d.z1*np.sqrt(.65)))
 d['clean4']=(d.metric<2.)&((d.ruwe4<1.35)|d.ruwe4.isna())&(d.ipd_frac_multi_peak4<=2)&(d.nearest4>3.)&(d.f8_new<.25)&(d.f_weighted<1.25)&(d.no_G8==0)&~d[['gaia_exoplanet_candidates','vari_eclipsing_binary','vari_planetary_transit']].any(axis=1)&(d.Te<=4350.)&(d.R<.73)&(d.M>.08)
 d['secure4']=d.clean4&(d.nearest4>4.)&(d.f8_new<.055)&(d.f_weighted<.35)&(d.pfrac>=.32)
 d['clear4']=d.clean4&d.Rlim.le(2.5)
 return d
def footprints(d):
 p=Path('../outer/kbridge/metadata/cheops_visits.json.gz')
 meta=load(p.with_name('cheops_source.json'))
 assert digest(p)==meta['subset_sha256']
 archive=json.loads(gzip.decompress(p.read_bytes()))
 frame=pd.DataFrame({n:archive[n]for n in ['ra_deg','dec_deg','status_published','db_lc_available']}).dropna()
 frame=frame[frame.status_published&frame.db_lc_available]
 d['cheops_sep']=separation(cKDTree(xyz(frame.ra_deg,frame.dec_deg)),xyz(d.ra,d.dec))
 print('CHEOPS visits',len(frame),'closest',d.cheops_sep.min(),flush=True)
 coords=SkyCoord(ra=d.ra.to_numpy()*u.deg,dec=d.dec.to_numpy()*u.deg)
 d['beta']=coords.barycentrictrueecliptic.lat.deg;d['gb']=coords.galactic.b.deg
 sec=positions(d)
 sec=sec[sec.sec<=110]
 d['nsectors']=d.source_id.map(sec.groupby('source_id').size()).fillna(0).astype(int)
 d['sectors']=d.source_id.map(sec.groupby('source_id')['sec'].apply(lambda v:' '.join(map(str,v))))
 B=np.asarray(load('../ffi/frontier_proposal.json')['beta'])
 m=d.tmag.values-14;b=d.gb.abs().values
 trend=np.exp(np.column_stack([m*0.+1,m,np.clip(m,0,None)**2,(b<22.),(b<12.),m*0.+1,m*0.])@B)
 d['t_hr']=trend;d['tess_extrap']=d.tmag>15.87
 d['t_z16']=.87e6*(1.6*.0091577/d.R)**2/trend*np.sqrt(19.*d.nsectors*d.nomdur/d.greenhouse)
 d['t_z25']=d.t_z16*(2.5/1.6)**2
 d['t_z25_blend']=d.t_z25/np.sqrt(1.+d.f_tess)
 print('Latitude and TESS ranges',d.beta.min(),d.beta.max(),d.nsectors.min(),d.nsectors.max(),flush=True)
def show(d):
 for tag,t in d.groupby('survey'):
  for name,z in [('all',t),('cut',t[t.clean4]),('strict',t[t.secure4]),('priority',t[t.clear4])]:
   print(tag,name,len(z),[(r,(z.Rlim<=r).sum().item())for r in [1.,1.6,2.,2.5,3.]],'RV',z.radial_velocity4.notna().sum(),'TESS',round(z.t_z25_blend.max(),2),flush=True)
  cols='source_id KIC g nearest4 R Te M greenhouse nq Rlim secure4 rv_nb_transits4 nsectors t_z25_blend'.split()
  print(t[t.clear4].sort_values('Rlim')[cols].head(12).round(3).to_string(index=False),flush=True)
if __name__=='__main__':
 d=recalc();footprints(d);show(d)
 d.to_csv(D/'opportunity.csv',index=False)
