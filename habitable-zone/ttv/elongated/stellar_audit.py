"""Kepler-1792 conditional host sensitivity from catalog parameters and prior discovery clocks."""
from freeze import D,load,save,read,digest
import math,io,zipfile,csv,sys
def limits(t,r,m,L=0.):
 y=t-5780.;L=L or r*r*(t/5772.)**4
 def period(c):return 365.256*(L/sum(v*y**i for i,v in enumerate(c)))**.75/math.sqrt(m)
 return [period([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),period([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]),t,r,m,L]
def assess():
 K='3967326';src='2052211416440880384'
 x=next(v for v in read(D/'cross.csv')if v['KIC']==K)
 assert x['GaiaDR3']==src
 with zipfile.ZipFile(D/'catalogs.zip')as z:
  def by_id(key):return next(v for v in csv.DictReader(io.StringIO(z.read(key).decode()))if v['source_id']==src)
  f=by_id('static/field120.csv');l=by_id('static/ap_115.csv')
 for n in ['static/host_schema.csv','static/host_ap.csv']:
  assert digest(D/n)==load(D/(n+'.meta.json'))['sha256']
 g=read(D/'static/host_ap.csv')[0]
 assert g['source_id']==src and all(g[v]==l[v]for v in ['teff_gspphot','radius_gspphot','mass_gspphot'])
 n=load(D/'stellar/nea.html.meta.json')
 assert n['url']=='https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-1792'
 old=dict(nea_q1_8=[5029,1.12,.99],nea_DR25=[5229,1.005,.878],tic8=[4985,.746776,.825,10.**(-.508264)])
 if (D/'stellar/nea.html').is_file():
  assert digest(D/'stellar/nea.html')==n['sha256']
  html=(D/'stellar/nea.html').read_text()
  for item in ["data-index='8' data-name='Q1-Q8 KOI Table'",'1.1200&plusmn;0.3000','5029.00&plusmn;200.00','0.9900&plusmn;0.3000','0.746776','0.825','-0.508264','5229','1.005','0.878','2.46352','3.69825']:assert item in html,item
 p,e,d,h=load(D/f'clock/{K}_4/prediction.json')['prediction']['mean']
 estimates=load(D/'model.json')[K]
 for key in estimates:assert all(abs(u-v)<1.e-8 for u,v in zip(estimates[key],limits(*estimates[key][2:])))
 for key,values in old.items():estimates[key]=limits(*values)
 for bound in ['lower','upper']:
  t,r,m,L=estimates['flame'][2:]
  estimates['flame_L_'+bound]=limits(t,r,m,float(l['lum_flame_'+bound]))
 ref=estimates['gsp'][-1]
 estimates['gsp_distance_dr4']=limits(*estimates['gsp'][2:5],ref*((1000./float(f['parallax']))/float(g['distance_gspphot']))**2)
 obs=[]
 for name,(recent,mars,t,r,m,L)in estimates.items():
  a=(m*(p/365.256)**2)**(1./3.);flux=L/a**2;fraction=(recent/p)**(4./3.)
  obs.append(dict(model=name,T=t,R=r,M=m,L=L,P_venus=recent,P_mars=mars,nominal_a=a,S=flux,S_over_recent=fraction,half_over_recent=fraction*2.**(4./3.),HZ=recent<=p<=mars,critical_L=L/fraction,critical_R=math.sqrt(L/fraction)/(t/5772.)**2,
                  conditional_Rp=r*109.076*math.sqrt(h*1.e-6),stellar_rho=1.408*m/r**3,extinction_offset_mag_fixed_d_and_BC=2.5*math.log10(L/ref)))
 return dict(kic=K,source_id=src,P=p,depth_ppm=h,units='day, ppm, degrees K, solar R M L, AU, S_earth, R_earth, g cm^-3, pc, magnitude',
            dr3_corrected_parallax=float(x['plxc']),dr3_distance=1000./float(x['plxc']),dr3_ext_A0=float(x['ExtA0']),dr3_fwd_dwarf=float(x['ProbCMD']),dr4_parallax=float(f['parallax']),dr4_distance=1000./float(f['parallax']),dr4_G=float(f['phot_g_mean_mag']),dr4_AG=float(g['ag_gspphot']),dr4_GSP_distance=float(g['distance_gspphot']),
            dr4_G0=float(f['phot_g_mean_mag'])-5.*math.log10(100./float(f['parallax']))-float(g['ag_gspphot']),models=obs)
if __name__=='__main__':
 v=assess()
 for z in v['models']:print(z['model'],*[round(z[k],4)for k in ('L','P_venus','S','S_over_recent','critical_L','critical_R','conditional_Rp','stellar_rho','extinction_offset_mag_fixed_d_and_BC')])
 if sys.argv[1:]==['write']:save(D/'stellar_audit.json',v)
 else:assert v==load(D/'stellar_audit.json')
