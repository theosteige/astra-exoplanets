"""Metadata-only ranking. All four opening criteria in the file are frozen before any exposures."""
from stage import *
from statistics import median
C=[[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],[1.107,1.332e-4,1.58e-8,-8.308e-12,-1.931e-15],[.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],[.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]]
def hz(t,m,r):
 l=r**2*(t/5772.)**4
 for row in C:
  flux=sum(c*(t-5780.)**j for j,c in enumerate(row))
  yield 365.256*(l/flux)**.75/math.sqrt(m)
def independent(scene,out):
 v=out['jhk']['x'];w=scene['x']
 if not v.get('Kmag')or v['delta']>1.0 or v['Cflg'][-1:]!='0'or v['Qflg'][-1:]not in ['A','B'] or v['Bflg'][-1:]!='1'or val(w,'parallax')<=0:return {}
 mk=val(v,'Kmag')+5.*math.log10(val(w,'parallax'))-10.
 if not 4.6<mk<9.8:return {}
 rad=1.9515-.3520*mk+.01680*mk**2
 mass=10.**sum(c*(mk-7.5)**j for j,c in enumerate([-.642,-.208,-8.43e-4,7.87e-3,1.42e-4,-2.13e-4]))
 return dict(MK=mk,IR_R=rad,IR_M=mass)
def rows(complete=True):
 g=load(D/'guards.json')['rows'];scenes=load(D/'scenes.json')
 ap={v['source_id']:v for v in csv.DictReader((A/'ap.csv').open())}
 labels=load(D/'aliases_40.json')if complete else None
 flags=set();ids={i for u in scenes for i in u['near_ids']}
 for tag in ['gaia_exoplanet_candidates','vari_planetary_transit','vari_eclipsing_binary']:
  checked=set()
  for p in A.glob(tag+'*.csv'):
   meta=load(p.with_suffix('.meta.json'));assert digest(p)==meta['sha256']
   checked.update(meta['sql'].split(' IN (')[-1][:-1].split(','))
   flags.update(q['source_id']for q in csv.DictReader(p.open()))
  assert checked==ids
 for a,b in zip(base(),scenes):
  k=a['KIC'];x=b['x'];xp=ap.get(b['dr4'],{})
  assert k==b['KIC']
  def summary(keys,d):return median([val(xp,j)for j in keys if val(xp,j)>0]or [float(a[d])])
  R=summary(['radius_flame','radius_gspphot'],'radius');M=summary(['mass_flame','mass_gspphot'],'mass')
  Te=val(xp,'teff_gspphot')or val(x,'teff')or val(a,'temperature')
  venus,green,maxg,mars=hz(Te,M,R)
  cdpp=1.12*val(a,'ks_med')*math.sqrt(.8/min(.8,val(a,'pfrac')))*math.sqrt(1.+b['weighted_g'])
  duration=1.8149*R*(green/M)**(1./3.)
  z1=.87*1.e6*(.0091577/R)**2/cdpp*math.sqrt(val(a,'usable_days')/green*(duration/3.)**.6)
  reach=math.sqrt(8./(z1*math.sqrt(.65)))
  eclipse=any('ECL'in z['var']for z in b['others'])or 'ECL'in x['phot_variable_best_class']or len(flags&set(b['near_ids']))>0
  safe=g[k]['ok']and b['coord_score']<2.5 and b['donor_score']<1.5 and b['nearest']>=4.5 and not eclipse
  safe&=min(b['dsep'][1:4])>=5.2 and b['dk']>-2.8 and b['weighted_g']<1.50
  safe&=all(z['known']or z['distance']>6.5 for z in b['others'])and val(x,'ruwe',1.)<1.35 and val(x,'ipd_frac_multi_peak')<=2.
  safe&=R<.68 and Te<4300 and M>.08
  info=dict(KIC=k,ra=a['ra'],dec=a['dec'],source_id=a['source_id'],dr4=b['dr4'],survey='background',donor=a['donor'],donor4=b['donor4'],mask=a['mask'],nq=a['nq'],g=a['g'],pfrac=a['pfrac'],crowd=a['crowd'],
    R=R,M=M,Te=Te,venus=venus,greenhouse=green,maxgreen=maxg,mars=mars,rv=a['rv'],rg=a['rg'],mg_orbit=a['mg_orbit'],em=a['em'],cdpp3=cdpp,nomdur=duration,reach0=a['reach'],Rlim=reach,
    collision_distance=g[k]['mutual'],min_guard_margin=g[k]['min_margin'],closest=b['nearest'],donor_sep=b['dsep'][2],dk=b['dk'],weighted_g=b['weighted_g'],pm=b['pm'],pm_d=b['pm_d'],variable=eclipse,clear=safe)
  ir={}
  if labels is not None:
   obj=labels[k];z=obj['tic']['x'];dd=obj['tic']['d']
   ir=independent(b,obj)
   same=(z['KIC']==k and z['delta']<1.0 and dd['KIC']==a['donor'] and dd['delta']<1.2)
   info.update(TIC=z['TIC'],gaia2=z['GAIA'],tmass=z['2MASS'],donor_tic=dd['TIC'],donor_gaia2=dd['GAIA'],donor_2mass=dd['2MASS'],same=same,MK=ir.get('MK',''),IR_R=ir.get('IR_R',''),IR_M=ir.get('IR_M',''))
   safe&=same
  optimistic=reach
  if ir:
   h=list(hz(Te,ir['IR_M'],ir['IR_R']))
   optimistic=reach*(ir['IR_R']/R)*(h[1]/green)**.25
  info.update(optimistic=optimistic,select=bool(safe and reach<=2.95 and optimistic<=2.52),secure4=bool(b['weighted_g']<=.60 and b['nearest']>5.7))
  yield info
def run(complete=False):
 data=list(rows(complete))
 for r in data:
  if not r['clear']and r['KIC']!='5689121':continue
  print(r['KIC'],r['nq'],round(r['donor_sep'],1),round(r['closest'],1),round(r['R'],2),round(r['Rlim'],2),round(r['optimistic'],2),r['select'])
 print('Clear',sum(z['clear']for z in data),'selected incl control',sum(z['select']for z in data))
 if complete:
  import io
  o=io.StringIO();w=csv.DictWriter(o,list(data[0]));w.writeheader();w.writerows(data)
  (D/'ranking.csv').write_bytes(o.getvalue().encode())
if __name__=='__main__':run('--complete'in sys.argv)
