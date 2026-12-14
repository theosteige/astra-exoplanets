"""Catalog-only HZ and calibration assessment, including sensitivity to disfavored historical radii."""
from schedule import *
from placement import wings
import re
def keyed(f,key='KIC'):return {v[key]:v for v in read(D/f)}
def build():
 a=keyed('identity.csv');c=keyed('cross.csv');t=keyed('tic.csv','TIC')
 seeds=keyed('identities.csv');meta=keyed('proposal.csv')
 p=read(D/'static/nea_stellar.csv');ko=read(D/'kois.csv')
 ps=read(D/'ps.csv');m=read(D/'masks.csv');q=keyed('menu.csv')
 field=read(D/'field.csv');prf=read(D/'known_prf.csv')
 ao=read(D/'static/viztbl8.tsv');rows=[];screen=[];power=[];blend=[]
 for k,u in seeds.items():
  r=a[k];main=cast(r);tic=t[u['TIC']];pos=c[k]
  kois=[v for v in ko if v['kepid']==k]
  name=next(v['hostname']for v in ps if v['KIC']==k)
  assert u['2MASS'].lstrip('J')==tic['2MASS']
  dist=1.e3/float(pos['plxc']);Mks=float(r['Ksmag'])-5.*math.log10(dist/10.)-.114*float(pos['ExtA0'])
  MKsR=1.9515-.352*Mks+.01680*Mks**2 if 4.6<Mks<9.8 else None
  # Single-wavelength check only to distinguish grossly discrepant DR25 solutions. No calibrated angular diameter.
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
  if k=='5080636':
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
  known=[v for v in ao if v['KIC1']==k]
  assert len(known)==int(meta[k]['AOcompanions'])
  sep=12.;nom=0.;stress=0.;maxppm=0.
  dep=1.e6*(.0091577*1.6/main.Rad)**2
  for i in near:
   d=float(i['sep_min']);dg=float(i['deltaG']);x,y=wings(d,-dg)
   g=float(i['G_flux_ratio']);n=x/(1e6-x);s=min(g,y/(1e6-y));sep=min(sep,d-.30)
   nom+=g if d<7. else n;stress+=g if d<7. else s
   if s>.00001:blend.append(dict(KIC=k,source=i['GaiaDR3'],band='Gaia G proxy',d=d,delta=dg,full_flux_ppm=1e6*g/(1.+g),nominal_ppm=x,stress_ppm=1e6*s/(1.+s),target_depth_ppm=dep,required_eclipse_nominal=dep/x,required_eclipse_stress=dep*(1.+s)/(1e6*s)))
   maxppm=max(maxppm,x)
  if known:
   assert k=='5080636'and len(known)==1
   i=known[0];d=num(i['Sep']);dk=num(i['DKmag']);sep=min(sep,d-.3);g=10.**(-.4*dk)
   nom+=g;stress+=10.*g
   blend.append(dict(KIC=k,source='Furlan 2017 B',band='K only. Kepler band unknown',d=d,delta=dk,full_flux_ppm=1e6*g/(1.+g),nominal_ppm=1e6*g/(1.+g),stress_ppm=1e7*g/(1.+10.*g),target_depth_ppm=dep,required_eclipse_nominal=dep*(1.+g)/(1e6*g),required_eclipse_stress=dep*(1.+10.*g)/(1e7*g)))
  gauges=dict(q[k],name=name,sep=sep+.35)
  if k=='5080636':gauges.update(confirmed=2,anchors='0.17689174 4.19450203',prior='6.35581289')
  if k=='9872283':gauges.update(prior='1.74611828')
  frac=lambda mode:1.-math.prod(1.-2*num(v['halfwidth_days'])/num(v['period'])for v in m if v['kepid']==k and (mode=='all'or v['mode']=='hard'))
  x=dict(sep=sep,h1=lo,h2=hi,dilution=1.+nom,mask=frac('nominal'),pmin=lo,pmax=hi)
  def trial(s,ext,setting=gauges):
   v=model(main,setting,kois,[v for v in prf if v['kepid']==k],ext,N=32768)
   power.append(dict(scenario=s,**v));return v
  nominal=trial('catalog intersection',x)
  heavy=trial('brighter contaminants',dict(x,dilution=1.+1.585*stress,mask=frac('all')))
  if k=='5080636':trial('all USP masked',dict(x,mask=frac('all')))
  legacy=method['DR25 legacy']
  trial('legacy intersection',dict(x,h1=max(lo,legacy[0]),h2=min(hi,legacy[1])))
  screen.append(dict(KIC=k,name=name,dr3_distance_pc=dist,plx_snr=float(pos['plxc'])/float(pos['e_plxc']),MKs=Mks,extinction_A0=pos['ExtA0'],Mann_R=MKsR,Blackbody_R=BB(float(r['Teff'])),old_R=main.radius,new_R=main.Rad,legacy_K_excess_mag=5.*math.log10(main.radius/BB(main.teff)),reference_band=' | '.join(selected),pmin=lo,pmax=hi,legacy_min=legacy[0],legacy_max=legacy[1],catalog_min=main.prv,catalog_max=main.pem,neighbors=len(near),separation=sep,ao=len(known),Gproxy_wing_ppm=maxppm,nominal_dil=1.+nom,bright_dil=1.+1.585*stress,mask=x['mask'],full_mask=frac('all'),prf_z=nominal['zmin'],joint16=nominal['room16'],joint23=nominal['room23'],conditional_3=nominal['common3'],conditional_2=nominal['common2'],zT16=nominal['ztest16'],rocky=nominal['rocky'],weight=nominal['common'],stress=heavy['conservative']))
 write(D/'stellar_checks.csv',rows);write(D/'power.csv',power);write(D/'summary.csv',screen);write(D/'leakage.csv',blend)
 for v in screen:print(v['KIC'],v['name'],*[round(v[q],5)for q in ['pmin','pmax','legacy_min','legacy_K_excess_mag','mask','prf_z','joint16','joint23','conditional_3','zT16','weight','stress']])
 print('sums',{q:sum(v[q]for v in screen)for q in ['weight','rocky','stress']})
if __name__=='__main__':build()
