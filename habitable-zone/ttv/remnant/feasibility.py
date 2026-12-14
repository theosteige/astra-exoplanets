"""Static opportunity calculation. Legacy radius and false-anchor alternatives retained."""
from schedule import *
from placement import wings
from shortlist import WATCH
import re
def keyof(file,key='KIC'):return {v[key]:v for v in read(D/file)}
def build():
 seeds=keyof('pilot.csv');assert set(seeds)==set(WATCH)
 raw=keyof('identity.csv');c=keyof('cross.csv');t=keyof('tic.csv','TIC');q=keyof('menu.csv')
 p=read(D/'static/nea_stellar.csv');ko=read(D/'kois.csv');m=read(D/'masks.csv')
 field=read(D/'field.csv');prf=read(D/'known_prf.csv')+[v for v in read(D/'legacy_prf.csv')if v['table']=='cumulative']
 rows=[];screen=[];power=[];blend=[];events=[]
 for k,r in seeds.items():
  main=cast(r);tic=t[r['TIC']];pos=c[k];kois=[v for v in ko if v['kepid']==k]
  name=next((a['kepler_name'].split()[0]for a in kois if a['kepler_name']),kois[0]['kepoi_name'])
  assert r['tic_tm'].lstrip('J')==tic['2MASS']
  dist=1.e3/float(pos['plxc']);Mks=float(r['Ksmag'])-5.*math.log10(dist/10.)-.114*float(pos['ExtA0'])
  MKsR=1.9515-.352*Mks+.01680*Mks**2 if 4.6<Mks<9.8 else None
  BB=lambda T:math.sqrt(10.**(-.4*(Mks-3.27))*math.expm1(14387.77/(2.159*T))/math.expm1(14387.77/(2.159*5772.)))
  method={}
  for s in p:
   if s['hostname']!=name:continue
   label=re.sub('<[^>]*>','',s['st_refname']).replace('&amp;','&').strip()
   p0=[num(s['st_'+v])for v in ('teff','rad','mass')];val=zone(*p0)
   if val:method[label]=val
  method['Berger 2020']=zone(float(r['Teff']),main.Rad,main.Mass,float(r['lum']))
  method['DR25 legacy']=zone(main.teff,main.radius,main.mass)
  method['TICv8']=zone(*[num(tic[e])for e in ('Teff','Rad','Mass','Lum')])
  if MKsR:method['Mann radius']=zone(float(r['Teff']),MKsR,main.Mass)
  method['stress equal binary']=zone(float(r['Teff']),main.Rad*2**-.5,main.Mass*.80,.5*float(r['lum']))
  selected=['Berger 2020','TICv8']
  if 'Fulton & Petigura 2018'in method:selected.append('Fulton & Petigura 2018')
  if MKsR:selected.append('Mann radius')
  if abs(main.radius/main.Rad-1.)<.15:selected.append('DR25 legacy')
  for ref,v in method.items():
   if not v:continue
   lo,hi,T,R,M,L=v
   rows.append(dict(KIC=k,name=name,source=ref,T=T,R=R,M=M,L=L,recent_Venus=lo,early_Mars=hi,intersection=int(ref in selected),R_BB=BB(T),required_K_excess_mag=5.*math.log10(R/BB(T))))
  lo=max(method[z][0]for z in selected);hi=min(method[z][1]for z in selected);assert lo<hi
  near=[v for v in field if v['host']==k and v['science']=='0']
  sep=12.;nom=0.;stress=0.;maxppm=0.
  dep=1.e6*(.0091577*1.6/main.Rad)**2
  for i in near:
   d=float(i['sep_min']);dg=float(i['deltaG']);x,y=wings(d,-dg)
   g=float(i['G_flux_ratio']);n=x/(1e6-x);s=min(g,y/(1e6-y));sep=min(sep,d-.30)
   nom+=g if d<7. else n;stress+=g if d<7. else s
   if s>.000001:blend.append(dict(KIC=k,source=i['GaiaDR3'],band='Gaia G proxy',d=d,delta=dg,full_flux_ppm=1e6*g/(1.+g),nominal_ppm=x,stress_ppm=1e6*s/(1.+s),target_depth_ppm=dep,required_eclipse_nominal=dep/x,required_eclipse_stress=dep*(1.+s)/(1e6*s)))
   maxppm=max(maxppm,x)
  anchors=[v['koi_period']for v in kois if v['koi_disposition']=='CONFIRMED']or [v['koi_period']for v in kois]
  masks=[v for v in m if v['kepid']==k]
  additional=[v['period']for v in masks if all(abs(num(v['period'])/num(s)-1.)>.001 for s in anchors)]
  gauges=dict(q[k],name=name,sep=sep+.35,anchors=' '.join(anchors),prior=' '.join(additional))
  for v in masks:
   h=1.815*main.Rad*(num(v['period'])/main.Mass)**(1./3.)
   ratio=num(v['hours'])/h
   events.append(dict(KIC=k,designation=v['label'],P=v['period'],published_duration_h=v['hours'],central_circular_h=h,ratio=ratio,ecc_proxy=max(0.,(ratio**2-1.)/(ratio**2+1.))))
  frac=lambda a:1.-math.prod(1.-2*a*num(v['halfwidth_days'])/num(v['period'])for v in masks)
  x=dict(sep=sep,h1=lo,h2=hi,dilution=1.+nom,mask=frac(1.),pmin=lo,pmax=hi)
  def trial(s,ext,setting=gauges):
   v=model(main,setting,kois,[v for v in prf if v['kepid']==k],ext,N=32768)
   power.append(dict(scenario=s,**v));return v
  nominal=trial('catalog intersection',x)
  heavy=trial('brighter contaminants',dict(x,dilution=1.+1.585*stress,mask=frac(2.)))
  legacy=method['DR25 legacy']
  trial('legacy intersection',dict(x,h1=max(lo,legacy[0]),h2=min(hi,legacy[1])))
  screen.append(dict(KIC=k,name=name,dr3_distance_pc=dist,plx_snr=float(pos['plxc'])/float(pos['e_plxc']),MKs=Mks,extinction_A0=pos['ExtA0'],Mann_R=MKsR,Blackbody_R=BB(float(r['Teff'])),old_R=main.radius,new_R=main.Rad,legacy_K_excess_mag=5.*math.log10(main.radius/BB(main.teff)),reference_band=' | '.join(selected),pmin=lo,pmax=hi,legacy_min=legacy[0],legacy_max=legacy[1],catalog_min=main.prv,catalog_max=main.pem,neighbors=len(near),separation=sep,Gproxy_wing_ppm=maxppm,nominal_dil=1.+nom,bright_dil=1.+1.585*stress,mask=x['mask'],full_mask=frac(2.),prf_z=nominal['zmin'],joint13=nominal['room13'],joint16=nominal['room16'],joint23=nominal['room23'],conditional_3=nominal['common3'],conditional_2=nominal['common2'],zT16=nominal['ztest16'],zT23=nominal['ztest23'],rocky=nominal['rocky'],weight=nominal['common'],stress=heavy['conservative'],isotropic=nominal['isotropic'],heavy23=heavy['room_stress23']))
 for fn,data in [('stellar_checks.csv',rows),('power.csv',power),('summary.csv',screen),('leakage.csv',blend),('anchor_density.csv',events)]:write(D/fn,data)
 for v in screen:print(v['KIC'],v['name'],*[round(v[q],5)for q in ['pmin','pmax','prf_z','joint13','joint16','joint23','heavy23','conditional_3','zT16','zT23','weight','stress','isotropic']])
 print('sums',{q:sum(v[q]for v in screen)for q in ['weight','rocky','stress','isotropic']})
if __name__=='__main__':build()
