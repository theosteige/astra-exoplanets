"""Static astrophysical checks against Gaia, WDS, Furlan, TIC, DR25 and original split inventories."""
from schedule import *
from alignment import sep,EPOCHS
def index(name,key='KIC'):return {v[key]:v for v in read(D/name)}
def process():
 cand=index('identity.csv');sh=index('shield.csv');inv=index('receipt.csv')
 near=json.loads((D/'margins.json').read_text());g=json.loads((D/'cones3.json').read_text());ti=index('tic.csv','TIC')
 stars=index('pairs.csv');menu=index('menu.csv');koi=read(D/'kois.csv');prf=read(D/'known_prf.csv')
 holds={(t['KIC'],t['q'])for t in read(D/'inventory.csv')}
 assert holds=={(t['KIC'],t['q'])for t in read(D/'pixel_inventory.csv')}and len(holds)==337
 img=read(D.parent/'companion/viztbl8.tsv')
 audit=json.loads((D/'shield.json').read_bytes())
 ddetail={};out=[];nom=[];cc=[];pdidentity={}
 for k,ident in cand.items():
  checks=[];warnings=[]
  if int(sh[k]['conflict']):
   assert k=='10187017'
   m=[v for v in audit['overlaps'][k]if v['guard']!='tess']
   assert len(m)==1 and m[0]['source']=='PROJECT/outer/north/guard_priority.csv' and m[0]['exact']
   pdidentity[k]=dict(initial=m,disposition='Static RV priority only. The owner independently confirmed no Kepler or other photometry used or reserved. This exception applies only to Kepler LC visits from the original allocation. All other instruments remain closed.')
   warnings.append('static_RV_guard')
  rs=inv[k];q=cast(stars[k]);a=g[k][0];t=ti[ident['TIC']];m=menu[k]
  assert not rs['missing']and rs['train']==rs['used']==q.train and rs['test']==rs['available']==q.test
  assert a['source_id']==ident['GaiaDR3']==ident['source_id']and int(ident['agrees'])and int(ident['tm_ok'])
  assert ident['tic_tm'].lstrip('J')==t['2MASS']and float(ident['kp_sep'])<.2
  assert not any(r['KIC1']==k for r in img)
  margin=min([float(sh[k]['next_kepler'])]+[v['min_sep']for v in near if v['KIC']==k])
  if margin<126.:checks.append('margin')
  peers=[];sep0=12.;flux=0.
  for z in g[k][1:]:
   d=min(sep(a,z,y)for y in EPOCHS[1:6]);dg=float(z['phot_g_mean_mag'])-float(a['phot_g_mean_mag'])
   if d<20:peers.append(dict(source=z['source_id'],sep=d,dG=dg,plx=z['parallax'],unc=z['parallax_error'],max_ppm=1.e6/(1.+10.**(.4*dg))))
   if d<6.:flux+=10.**(-.4*dg)
   if d<6. and dg<3.75 or d<20 and dg<1.5:checks.append('bright_field')
   if d<9. and dg<6.:warnings.append('neighbor_EB_possible')
   if d<145. and float(z['phot_g_mean_mag'])<9.5:checks.append('saturation_risk')
   sep0=min(sep0,d-.3)
  if m['sep']:warnings.append('resolved_WDS')
  frows=read(D/f'static/wds_{k}_id.tsv')if m['sep']else []
  assert all(float(v['sep2'])>=float(m['sep'])for v in frows)
  good=zone(*[num(t[j])for j in ['Teff','Rad','Mass','Lum']])
  if not good:checks.append('missing_TIC_hz');good=[1.,1.]
  geo=dict(sep=sep0,h1=good[0],h2=good[1],dilution=1.+flux)
  score=model(q,m,[v for v in koi if v['kepid']==k],[v for v in prf if v['kepid']==k],geo,N=16384)
  if score['common']<.001:checks.append('power')
  if not score['nprf']:checks.append('no_PRF_scale')
  if score['common3']<.035:warnings.append('mostly_two')
  if score['h2']<=score['h1']:checks.append('stellar_disagreement')
  detail=dict(gaia=peers,wide=peers,tic=good,wds=frows,dr25=zone(q.teff,q.radius,q.mass),berger=zone(q.Teff and float(q.Teff),q.Rad,q.Mass,float(q.lum)))
  ddetail[k]=detail
  nv=dict(KIC=k,name=q.kepler_name,TIC=ident['TIC'],Nplan=m['confirmed'],margin=margin,tess_overlap=sh[k]['tess_flag'],HZ1=score['h1'],HZ2=score['h2'],sep_image=m['sep'],sep_lower=score['sep'],primary_Rscale=math.sqrt(1.+flux),field_G_flux=flux,scale=score['scale'],zmin=score['zmin'],zstress=score['zstress'],flags=' '.join(sorted(set(checks))),warnings=' '.join(sorted(set(warnings))),imaging=q.telescopes)
  nom.append(nv)
  out.append(dict(score,flags=nv['flags']))
  cc.append(dict(stars[k],arch_min=m['sep'],imaging_comp=0,anchors=m['anchors'],sched=score['sched3'],gap=score['sched2'],rank=score['priority']))
 out.sort(key=lambda v:-v['priority'])
 write(D/'power.csv',out);write(D/'potential.csv',cc);write(D/'triage.csv',nom);save(D/'neighbors.json',ddetail);save(D/'exception.json',pdidentity)
 for p in out:
  print(p['KIC'],p['name'],*[round(p[s],5)for s in ['h1','h2','common3','common2','room16','common','rocky','double']],p['flags'])
 select=[s for s in out if not s['flags']]
 print('good',len(select),'sums',{k:sum(r[k]for r in select)for k in ['common','conservative','isotropic','broad','rocky','double','triple']})
if __name__=='__main__':process()
