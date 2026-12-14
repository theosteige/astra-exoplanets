"""Static scene triage. Clock masks and phase predictions are excluded."""
from alignment import *
import numpy as np
def zone(T,R,M,L=0.):
 if not T or not R or not M or M<=0. or R<=0 or not 2600<=T<=7200:return None
 y=T-5780.;L=L or R**2*(T/5772.)**4
 def period(c):return 365.256*(L/sum(v*y**i for i,v in enumerate(c)))**.75/math.sqrt(M)
 return [period([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),period([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]),T,R,M,L]
def wings(d,delta):
 ratio=.5*(math.exp(-(d/6.73)**2)+.406**2/(d*d+.406**2))*10**(.4*delta)
 return 1.e6*ratio/(1.+ratio),1.e6*10.*ratio/(1.+10.*ratio)
def sky(a,b,year):
 ax,ay=position(a,year);bx,by=position(b,year)
 return (bx-ax)*3600*math.cos(math.radians((ay+by)*.5)),(by-ay)*3600
def vet():
 data=json.loads((D/'cones.json').read_text())
 ga={v['source_id']:v for p in sorted((D/'static').glob('ap_*.csv'))for v in read(p)}
 fields={r['KIC']:r for r in read(D/'identity.csv')}
 earlier={v['KIC']:v for v in read(D/'shield.csv')}
 pre={v['KIC']:v for v in read(D/'design.csv')+read(D/'potential_controls.csv')[:12]}
 inv={(r['KIC'],int(r['q']))for r in read(D/'inventory.csv')};pix={(r['KIC'],int(r['q']))for r in read(D/'pixel_inventory.csv')}
 models={};near={};metadata=[];candidates=[]
 val=lambda z:float(z or 0.)
 for k,r in fields.items():
  star=data[k][0];b=float(star['phot_g_mean_mag']);scene=near[k]=[]
  for u in data[k][1:]:
   d=min(sep(star,u,y)for y in EPOCHS[1:6]);dg=val(u['phot_g_mean_mag'])-b;ppm,stress=wings(d,-dg)
   scene.append(dict(source_id=u['source_id'],sep=d,dG=dg,G=val(u['phot_g_mean_mag']),flux=10.**(-.4*dg)/(1.+(d/6.)**5),class4=u['phot_variable_best_class'],maxppm=ppm,max10=stress))
  scene.sort(key=lambda a:a['sep'])
  radius=lambda col,cut:min((v['sep']for v in scene if v[col]<cut),default=999.)
  flags=[]
  if val(r['agreement'])>=.15 or val(r['kp_sep'])>=1.5:flags.append('identity')
  if not(r['pmra']and r['pmdec']):flags.append('motion')
  if not int(r['tm_ok']):flags.append('alias')
  if min(b,val(r['kepmag']))<10.2:flags.append('saturated')
  if radius('G',9.)<180. or radius('G',12.)<35.:flags.append('bleed')
  v=dict(**r,bright9=radius('G',9.),bright12=radius('G',12.),dG6=radius('dG',6.),dG3=radius('dG',3.),flux=sum(v['flux']for v in scene))
  p=pre[k];h=ga.get(star['source_id'],{});a=earlier[k];m=models[k]={}
  for key,T,R,M,L in [('berger',val(p['Teff']),val(p['Rad']),val(p['Mass']),val(p['lum'])),('gsp',val(h.get('teff_gspphot')),val(h.get('radius_gspphot')),val(h.get('mass_gspphot')),0.),('flame',val(h.get('teff_gspphot')),val(h.get('radius_flame')),val(h.get('mass_flame')),val(h.get('lum_flame')))]:
   z=zone(T,R,M,L)
   if z:m[key]=z
  assert 'berger'in m
  z=m['berger']
  inner=max(t[0]for t in m.values());outer=min(t[1]for t in m.values())
  if int(a['conflict']):flags.append('guard')
  if v['dG6']<4.0 or v['flux']>.10:flags.append('crowd')
  if not star['ruwe'] or val(star['ruwe'])>1.35 or val(star['ipd_frac_multi_peak'])>5 or star['phot_variable_best_class']in ('ECL','EP','PLANETARY_TRANSIT'):flags.append('stellar')
  if len(m)<2 or inner>=outer:flags.append('parameter')
  if any(not .68<z[3]/t[3]<1.42 for t in m.values()):flags.append('mismatch')
  if any(t['class4']=='ECL' and t['sep']<16. and t['max10']>65. for t in scene):flags.append('nearEB')
  qs={q for j,q in inv if j==k}
  pqs={q for j,q in pix if j==k}
  declared={i+1 for i,h in enumerate(v['quarters'])if h=='1'}
  if qs!=declared:
   assert declared-qs=={4} and qs<=declared
  if not qs<=pqs:flags.append('noTPF')
  if len(qs)<4 or len({q%4 for q in qs})<2:flags.append('calendar')
  if float(p.get('weight')or 1.)<=0:flags.append('low_yield')
  sc=bool(int(v['science']))
  if sc and inner>float(p['prv'])*1.6:flags.append('hot')
  v.update(flags=' '.join(flags),class4=star['phot_variable_best_class'],ruwe=val(star['ruwe']),ipd=val(star['ipd_frac_multi_peak']))
  metadata.append(v)
  candidates.append(dict(KIC=k,science=int(sc),flags=v['flags'],T=z[2],R=z[3],M=z[4],L=z[5],P=z[0],End=z[1],all_lo=inner,all_hi=outer,flux=v['flux'],dG6=v['dG6'],tess_flag=a['tess_flag'],qset=' '.join(map(str,sorted(qs))),miss=' '.join(map(str,sorted(declared-qs))),weight=p.get('weight',0.)))
 save(D/'near.json',near);save(D/'model.json',models);write(D/'metadata.csv',metadata);write(D/'vet.csv',candidates)
 print('stellar fits',len(ga),'eligible',sum(not r['flags']for r in candidates),'controls',sum(not r['science']and not r['flags']for r in candidates))
 print('flags',Counter(a for r in candidates for a in r['flags'].split()))
 for x in candidates[:20]:print(x['KIC'],x['science'],x['flags']or'OK',*[round(x[z],3)for z in ('T','R','P','all_lo','all_hi','flux','dG6')],flush=True)
if __name__=='__main__':vet()
