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
 pre={v['KIC']:v for v in read(D/'preflight.csv')if v['suitable']=='True'}
 base={v['KIC']:v for v in read(D/'residual.csv.gz')}
 claims={x['KIC']:x for x in read(D/'static/ullman1.tsv')}
 catalog={v['kepid']:v for v in read(K/'ks.csv.gz')if v['kepid']in fields}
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
  if min(b,val(r['kepmag']))<12.:flags.append('bright')
  if radius('G',9.)<180 or radius('G',12.)<35.:flags.append('bleed')
  metadata.append(dict(**r,bright9=radius('G',9.),bright12=radius('G',12.),dG6=radius('dG',6.),flux=sum(v['flux']for v in scene),flags=' '.join(flags)))
 F={m['KIC']:m for m in metadata}
 for k,p in pre.items():
  v=F[k];s=data[k][0];g=ga[s['source_id']];a=earlier[k];j=p['prior'];t=catalog[k];b=base[k]
  m={};models[k]=m
  for key,T,R,M,L in [('color',val(p['T']),val(p['R']),val(b['M']),0.),('gsp',val(g['teff_gspphot']),val(g['radius_gspphot']),val(g['mass_gspphot']),0.),('flame',val(g['teff_gspphot']),val(g['radius_flame']),val(g['mass_flame']),val(g['lum_flame'])),('lum',val(g['teff_gspphot']),val(g['radius_gspphot']),val(g['mass_gspphot']),val(g['lum_flame']))]:
   if key=='lum'and (not L or 'flame'in m):continue
   z=zone(T,R,M,L)
   if z:m[key]=z
  if k in claims:
   h=claims[k];w=zone(*[val(h[z])for z in ('Teff','R*','M*')])
   if w:m['spec']=w
  z=m.get('gsp')or m.get('flame')or m['color']
  inner=max(t[0]for t in m.values());outer=min(t[1]for t in m.values())
  sep_min=min((sep(data[k][0],data[j][0],yr)for yr in EPOCHS),default=999.)if j else float(a['adjacent'])
  wing,stress=wings(sep_min,val(v['G'])-val(F[j]['G']))if j else (0.,0.)
  flags=[v['flags']]
  if j and F[j]['flags']:flags.append('guard_'+F[j]['flags'].replace(' ','_'))
  if int(a['conflict'])or min(float(a['adjacent']),sep_min)<=60.:flags.append('guard')
  if v['dG6']<5. or v['flux']>.1:flags.append('crowd')
  if val(s['ruwe'])>1.35 or val(s['ipd_frac_multi_peak'])>5 or s['phot_variable_best_class']in ('ECL','EP','PLANETARY_TRANSIT'):flags.append('stellar')
  if not 'gsp'in m and not('spec'in m or 'flame'in m):flags.append('parameter')
  if not .085<z[3]<=.55 or not 2600.<z[2]<=4100. or inner>=outer:flags.append('model')
  if float(p['R'])/z[3]<.58 or float(p['R'])/z[3]>1.58:flags.append('mismatch')
  if j and abs(val(v['G'])-val(F[j]['G']))>3.8:flags.append('contrast')
  if p['pflag']=='True':flags.append('prior')
  flags=[x for x in flags if x]
  p0=max(z[0]*1.17,1.06*inner);d=.8*1.815*z[3]*(p0/z[4])**(1./3.)
  noise=float(t['rrmscdpp01p5'])if d<=2.25 else float(t['rrmscdpp03p0'])
  strength=.8e6*(.0091577*1.6/z[3])**2/((1.+v['flux'])*noise)
  ratio=float(t['dutycycle'])*float(t['dataspan'])/int(p['nq'])/p0
  nt,nv=[ratio*len(p[key].split())for key in ('projection_train','projection_test')]
  pred=[strength*math.sqrt(n)for n in (nt,nv)]
  if min(nt/2.8,nv/1.8)<1 or min(pred[0]/7.,pred[1]/4.3)*(2.5/1.6)**2<1:flags.append('low_yield')
  qset=' '.join(map(str,[i+1 for i,h in enumerate(v['quarters'])if h=='1']))
  assert qset==p['qset']
  candidates.append(dict(KIC=k,peer=j,flags=' '.join(flags),T=z[2],R=z[3],M=z[4],all_lo=inner,all_hi=outer,P0=p0,days=float(t['dutycycle'])*float(t['dataspan']),noise=noise,trainN=nt,testN=nv,t16=pred[0],v16=pred[1],depth16=.8e6*(.0091577*1.6/z[3])**2,peer_min=sep_min,wingppm=wing,stressppm=stress,flux=v['flux'],dG6=v['dG6'],minDX=p['dxmin'],tess_flag=a['tess_flag'],qset=qset,earlier_t=p['projection_train'],earlier_v=p['projection_test']))
 save(D/'near.json',near);save(D/'model.json',models);write(D/'metadata.csv',metadata);write(D/'vet.csv',candidates)
 for x in candidates:print(x['KIC'],x['peer']or'-',x['flags']or'OK',*[round(x[z],3)for z in ('T','R','all_lo','all_hi','t16','v16','flux','dG6','wingppm')],flush=True)
if __name__=='__main__':vet()
