"""Static imaging, brightness, timing opportunity and per-target localization model. No photometry."""
from sample import *
from alignment import sep,position,EPOCHS
import statistics as st
def idx(key,name):return {w[key]:w for w in rows(D/name)}
def num(q):return float(q)if q is not None and str(q).strip()not in ['','nan']else None
def zone(T,R,M,L=0.):
 if not T or not R or not M or R<=0 or M<=0 or not 2600<=T<=7200:return None
 y=T-5780.;L=L or R*R*(T/5772.)**4
 per=lambda coeff:365.256*(L/sum(a*y**i for i,a in enumerate(coeff)))**.75/math.sqrt(M)
 return [per([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),per([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]),T,R,M,L]
def offset(x,y,epoch):
 a,b=position(x,epoch);ra,de=position(y,epoch)
 return [(ra-a)*3600*math.cos(math.radians((b+de)/2)),(de-b)*3600]
def polar(r,pa):return [r*math.sin(math.radians(pa)),r*math.cos(math.radians(pa))]
def wdsxy(r):
 if not r['sep2']or not r['pa2']:return None
 return polar(float(r['sep2']),float(r['pa2']))
def nearxy(a,b):
 return math.hypot(a[0]-b[0],a[1]-b[1])if a and b else 1.e6
def bound(z):
 opts=['DVmag','DF555W','DF775W','Dimag','Dzmag','DLP600','D562nm','D692nm','D880nm']
 data={key:(num(z[key]),num(z['e_'+key]))for key in opts+['DJmag','DHmag','DKmag']if z[key]}
 # Clearly separate optical from NIR. Bounds are only provisional color stress scenarios.
 op=[v-2.*(s or .25)for key,(v,s)in data.items()if key in opts]
 if op:floor=min(op)-.4
 elif data:floor=min(v-2.*(s or .25)for v,s in data.values())-2.0
 else:floor=0.
 max_ratio=10**(-.4*floor)
 return dict(bands=data,optical=bool(op),delta_floor=floor,single_max_ppm=1.e6*max_ratio/(1.+max_ratio))
def analyze():
 ft=tsv(D/'viztbl8.tsv');corr=tsv(D/'furlan_companions.tsv')
 survey=rows(D/'potential.csv');anchors=rows(D/'known_prf.csv');assert len(survey)==35
 assert len(ft)==2297 and len(corr)==3806
 wds=idx('KIC','wds.csv');wrows=tsv(D/'static/wds_aggregate.tsv')
 if not wrows:wrows=[o for fp in sorted((D/'static').glob('wds_*_id.tsv'))for o in tsv(fp)]
 cones=load(D/'cones3.json')
 models={};detail={};out=[]
 margin=load(D/'margins.json')
 ok=idx('KIC','identity.csv');ti=idx('TIC','tic.csv');sh=idx('KIC','shield.csv')
 records=idx('KIC','receipt.csv')
 tpf={(v['KIC'],v['q'])for v in rows(D/'pixel_inventory.csv')}
 curves={(v['KIC'],v['q'])for v in rows(D/'inventory.csv')};assert tpf==curves and len(tpf)==559
 for host in survey:
  k=host['KIC'];ident=ok[k];t=ti[ident['TIC']];a=cones[k][0]
  assert t['2MASS']==ident['tm'].split()[-1].lstrip('J') and a['source_id']==ident['GaiaDR3']==ident['source_id']
  assert host['test']==records[k]['test']and host['train']==records[k]['train']
  assert not records[k]['missing']and set(records[k]['available'].split())<=set(host['test'].split())
  astro=zone(*[num(host[x])for x in ['Teff','Rad','Mass','lum']])
  assert math.isclose(astro[0],float(host['prv']),rel_tol=1.e-6) and math.isclose(astro[1],float(host['pem']),rel_tol=1.e-6)
  other=zone(*[num(t[x])for x in ['Teff','Rad','Mass','Lum']])
  old=zone(*[num(host[x])for x in ['teff','radius','mass']])
  models[k]=dict(berger=astro,tic=other,dr25=old)
  comp=[z for z in ft if z['KIC1']==k];assert int(host['imaging_comp'])==len(comp)
  wc=wds[k];dups=[z for z in wrows if z['WDS']==wc['WDS']];assert len(dups)==int(wc['count'])
  mask=[];warn=[]
  if records[k]['available']!=host['test']:mask.append('incomplete_calendar')
  if wc['exclusions']:mask.append('binary_or_astrometric')
  if wc['cmd']!='Dwarf':mask.append('CMD')
  if float(ident['kp_sep'])>=1.5 or not int(ident['agrees']):mask.append('identity')
  if min(float(host['kepmag']),float(ident['G']))<10.25:mask.append('saturation')
  if int(sh[k]['conflict']):mask.append('geometric_conflict')
  lo=min([float(sh[k]['next_kepler'])]+[q['min_sep']for q in margin if q['KIC']==k])
  if lo<=125.5:mask.append('archive_margin')
  if not other or not old:mask.append('stellar_coverage')
  limits=[q for q in models[k].values()if q];lp=max(q[0]for q in limits);hp=min(q[1]for q in limits)
  cc=[z for z in corr if z['KOI']==comp[0]['KOI']]
  primary=next((num(z['Avg'])for z in cc if z['Orbit'].lower()=='primary'),None)
  image=[]
  for z in comp:
   w=bound(z);s=float(z['Sep']);xy=polar(s,float(z['PA']))
   image.append(dict(id=z['m_KOI'],sep=s,error=float(z['e_Sep']or .05),PA=float(z['PA']),xy=xy,**w))
  n=sorted([z['sep']for z in image]);assert len(n)>0
  if min(n)<1.:mask.append('subarcsecond')
  if primary and primary>1.015:mask.append('dilution')
  if not primary:warn.append('Rcorr_unknown')
  if not all(z['optical']for z in image):warn.append('no_optical_bounds')
  candidates=[];lateral=[]
  for z in dups:
   xy=wdsxy(z);d=min(nearxy(xy,a0['xy'])for a0 in image)
   if d>.36:
    candidates.append(z)
    if xy is not None and min(nearxy([-xy[0],-xy[1]],i['xy'])for i in image)<.36:warn.append('WDS_PA_reversal')
    if xy is None or float(z['sep2'])<1.:mask.append('WDS_close')
    else:lateral.append(float(z['sep2']))
  if candidates:warn.append('additional_WDS')
  nearby=[]
  for b in cones[k][1:]:
   d=min(sep(a,b,y)for y in EPOCHS[1:6]);delta=float(b['phot_g_mean_mag'])-float(ident['G'])
   xy=offset(a,b,2012.0);gap=min(nearxy(xy,z['xy'])for z in image)
   if d<15:nearby.append(dict(source=b['source_id'],sep=d,dG=delta,xy=xy,closest_Furlan=gap))
   if gap>.36 and d<10:lateral.append(d)
   if d<6 and delta<3.75:mask.append('bright_field')
   if d<9 and delta<6:warn.append('field_PRF')
   if d<20 and delta<1.5:mask.append('bright_field')
   if d<145 and float(b['phot_g_mean_mag'])<9.5:mask.append('saturation_risk')
  empirical=[];known=[]
  for z in anchors:
   if z['kepid']!=k:continue
   v=[num(z[m])for m in ['koi_dicco_mra_err','koi_dicco_mdec_err','koi_dicco_msky_err']]
   sn=num(z['koi_model_snr'])
   if any(y is None or y<=0 for y in v)or not sn:continue
   coeff=sn*max(v)
   empirical.append(coeff);known.append(dict(label=z['kepoi_name'],z=sn,errors=v,coefficient=coeff))
  if not known:mask.append('no_PRF_scale')
  scale=st.median(empirical)if known else 1.e6
  sep0=min([m['sep']-2.*m['error']for m in image]+[d-.25 for d in lateral])
  floor=.15
  needed=lambda c,b:3.*c/math.sqrt(sep0**2-(3*b)**2)if sep0>3*b else 1.e6
  threshold=needed(scale,.15);stress=needed(1.5*scale,.30)
  total=float(host['sn16'])/max(1.,(primary or 1.)**2)
  reach=lambda z:1.6*math.sqrt(z/max(.001,total))
  if threshold>total*(2.5/1.6)**2:mask.append('localization')
  if stress>total:warn.append('difficult_localization')
  if float(host['sched'])<.015:mask.append('coverage')
  depth=1.e6*(1.6/(109.076*float(host['Rad'])))**2/(primary or 1.)**2
  maxflux=max(z['single_max_ppm']for z in image)
  if maxflux>=depth or candidates:warn.append('neighbor_EB_possible')
  if float(host['rank'])<.00005:warn.append('low_yield')
  if not lp<hp:mask.append('no_joint_HZ')
  detail[k]=dict(known=known,Furlan=image,extra_WDS=candidates,wide=nearby,Rcorr=cc)
  v=dict(KIC=k,name=host['kepler_name'],tid=ident['TIC'],source_id=ident['source_id'],ra16=ident['ra16'],dec16=ident['dec16'],pmra=ident['pmra'],pmdec=ident['pmdec'],near_Kepler=lo,tess_overlap=sh[k]['tess_flag'],Nplan=host['nknown'],HZ1=lp,HZ2=hp,S=host['sched'],rank=host['rank'],imaged=len(image),tpf=len(records[k]['used'].split())+len(records[k]['available'].split()),sep_image=n[0],sep_lower=sep0,n_PRF=len(known),prf_scale=scale,estimate16=total,Rmin=reach(threshold),zmin=threshold,Rstress=reach(stress),zstress=stress,delta16=depth,max_companion_ppm=maxflux,primary_Rscale=primary,flags=' '.join(sorted(set(mask))),warnings=' '.join(sorted(set(warn))))
  out.append(v)
  print(k,host['kepler_name'],*(round(v[q],2)for q in ['Rmin','Rstress','sep_image','prf_scale','estimate16']),v['flags']or'OK',v['warnings'])
 save(D/'triage.csv',out)
 for p,z in [('neighbors.json',detail),('model.json',models)]: (D/p).write_text(json.dumps(z,indent=1,allow_nan=False)+'\n')
 print('flags',collections.Counter(q for a in out for q in a['flags'].split()),'possible',sum(not o['flags']for o in out))
if __name__=='__main__':analyze()
