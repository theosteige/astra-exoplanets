"""Scheduling comparison with full and partial companion contamination. No exposure data."""
from schedule import *
from placement import wings
def keyed(f,col='KIC'):return {z[col]:z for z in read(D/f)}
def compute():
 rows=read(D/'initial.csv');ident=keyed('identity.csv');w=keyed('warning.csv');m=keyed('menu.csv')
 cross=keyed('cross.csv');ti=keyed('tic.csv','TIC');receipts=keyed('receipt.csv')
 peers=read(D/'field.csv');ko=read(D/'all_kois.csv');prf=read(D/'known_prf.csv')
 ng=read(D/'shield.csv')+read(D/'neighbor_shield.csv')
 by=json.loads((D/'shield.json').read_text());margins=json.loads((D/'margins.json').read_text())
 def overlaps(t):return by['overlaps'][t['KIC']]if int(t['science'])else by['others'][t['gaia']]
 assert {(v['KIC'],v['q'])for v in read(D/'inventory.csv')}=={(v['KIC'],v['q'])for v in read(D/'pixel_inventory.csv')}
 out=[];details=[];exceptions={};weights=[];provisional=[]
 for row in rows:
  k=row['KIC'];q=cast(row);a=ident[k];xu=cross[k];ref=m[k];fov=[z for z in peers if z['host']==k and z['science']=='0'];guard=[z for z in ng if z['host']==k];check=[];warnings=[]
  tic=ti[a['TIC']];r=receipts[k]
  assert q.train==r['used']==r['train']and q.test==r['test']==r['available']and not r['missing']
  assert a['GaiaDR3']==a['source_id']==xu['GaiaDR3'] and xu['TIC']==a['TIC'] and a['tic_tm'].lstrip('J')==tic['2MASS']
  if num(a['kp_sep'])>.23 or num(a['tm_ok'])!=1:check.append('id')
  if min(float(t['kepler'])for t in guard)<=125.:check.append('active_Kepler')
  if min(float(t['timing'])for t in guard)<=180.:check.append('timing')
  if min(float(t['other'])for t in guard)<=400.:
   ext={z['source']for t in guard for z in overlaps(t)if z['guard']=='other'}
   if ext=={'PROJECT/outer/north/guard_priority.csv'}and k in ('6063220','10318874'):
    exceptions[k]=dict(scope='Kepler LC only, same discovery receipts as parent. North RV inventory only. Prior TESS visits and tests remain closed.',sources=sorted(ext))
    warnings.append('north_static')
   else:check.append('other')
  marginal=min([num(t['adjacent'])for t in guard]+[t['min_sep']for t in margins if t['KIC']==k])
  if marginal<126.:check.append('neighbor_guard')
  if num(w[k]['margin'])<12.:check.append('corner_margin')
  if w[k]['aligned']:check.append('saturation')
  if not row['telescopes']:check.append('no_imaging')
  if xu['FlagCMD']!='Dwarf':check.append('CMD')
  if xu['FlGaiaVarBin']=='1'or xu['FlNSS']=='1'or num(xu['RUWE'],99.)>1.3:check.append('NSS_RUWE_var')
  if ref['EB']and not ref['EB_anchor']:check.append('unexplained_EB')
  if ref['EB_anchor']:warnings.append('EB_same_period')
  if ref['prior']:warnings.append('other_orbit')
  if num(ref['anchors'].split()[0])<.9:warnings.append('frequent_mask')
  if q.Ncomp_imaged and int(q.Ncomp_imaged)>0:warnings.append('AO_blend')
  if xu['FlNEAsysnum']=='1'and not any(z['kinematic']=='1' and num(z['G'])<19. for z in fov):warnings.append('unidentified_binary')
  nominal=stress=gf=0.;lower=12.;nearest=999.;maxppm=0.
  for z in fov:
   d=num(z['sep_min']);dg=num(z['deltaG']);frac=num(z['G_flux_ratio'])
   if d<145. and num(z['G'])<9.5:check.append('very_bright')
   if d<6. and dg<3.75 or d<20. and dg<1.5:warnings.append('blend')
   if d<7.:gf+=frac
   if d<12.:lower=min(lower,d-.30)
   nearest=min(nearest,d)
   tr,cr=wings(d,-dg);n=tr/(1.e6-tr);ss=min(frac,cr/(1.e6-cr))
   nominal+=n;stress+=ss
   maxppm=max(maxppm,tr)
   if max(tr,cr)>10. or num(z['kinematic'])>0:
    depth=(.0091577*1.6/q.Rad)**2*1.e6
    details.append(dict(KIC=k,source=z['GaiaDR3'],kic_peer=z['KIC'],sep=d,dg=dg,wings_ppm=tr,wings_x10_ppm=cr,full_flux_ppm=frac*1e6/(1.+frac),target_depth_ppm=depth,required_eclipse_nominal=depth/(1e6*n),required_eclipse_stress=depth/(1e6*ss)))
  # Bound close blends by their full listed G flux. No color or throughput inference.
  dil=1.+max(gf,nominal)
  alt=zone(*[num(tic[x])for x in ('Teff','Rad','Mass','Lum')])
  if not alt:check.append('TIC_missing');alt=[q.pem,q.prv]
  geo=dict(sep=lower,h1=alt[0],h2=alt[1],dilution=dil)
  anchor=[z for z in ko if z['kepid']==k];reg=[z for z in prf if z['kepid']==k]
  score=model(q,ref,anchor,reg,geo,N=16384)
  alt_run=model(q,ref,anchor,reg,dict(geo,dilution=1.+max(gf,stress)*1.58),N=16384)
  if not score['nprf']:check.append('no_PRF')
  if score['common']<.0005:check.append('power')
  if score['h2']<score['h1']:check.append('no_HZ')
  if score['common3']<.05:check.append('calendar')
  if maxppm>100.:warnings.append('possible_EB')
  nv=dict(KIC=k,name=q.kepler_name,flags=' '.join(sorted(set(check))),warnings=' '.join(sorted(set(warnings))),margin=marginal,tess_overlap=int(guard[0]['tess_flag']),neighbor=nearest,full7=gf,wings=nominal,stress=stress,scale_R=math.sqrt(dil),maxppm=maxppm,weight=score['common'],rocky=score['rocky'],conservative=score['conservative'],stress_weight=alt_run['conservative'],stress_geometric=alt_run['common'],common3=score['common3'],common2=score['common2'],room16=score['room16'],zmin=score['zmin'],zstress=score['zstress'],Pmin=score['h1'],Pmax=score['h2'],priority=score['priority'])
  out.append(nv);weights.append(dict(score,flags=nv['flags']))
 out.sort(key=lambda v:-v['priority']);write(D/'triage.csv',out);write(D/'power.csv',weights);write(D/'leakage.csv',details);save(D/'exceptions.json',exceptions)
 for v in out:print(v['KIC'],v['name'],*[round(v[q],5)for q in ['common3','room16','weight','rocky','stress_weight','zstress','maxppm']],v['flags'],'|',v['warnings'])
 selected=[v for v in out if not v['flags']]
 print('remaining',len(selected),'sums',{k:sum(v[k]for v in selected)for k in ['weight','rocky','stress_weight']})
if __name__=='__main__':compute()
