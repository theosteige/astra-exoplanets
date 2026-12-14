"""Propagate catalog positions to the Kepler mid-mission epoch. No images or time series."""
from modern import *
import math
def val(x,k,d=0.):return float(x[k])if x.get(k)else d
def point(x,t):
 a,b=val(x,'ra'),val(x,'dec');f=(t-val(x,'ref_epoch',2016.))/3.6e6
 return a+f*val(x,'pmra')/math.cos(math.radians(b)),b+f*val(x,'pmdec')
def sep(x,y,t):
 a,b=point(x,t);ra,dec=point(y,t);return math.hypot((ra-a)*math.cos(math.radians(b)),dec-b)*3600.
def match():
 rows=planned();m=[];allids=set()
 for i in range(0,len(rows),14):
  obs=list(csv.DictReader((A/f'cone{i:03d}.csv').open()))
  for x in rows[i:i+14]:
   score=lambda z:(sep(x,z,2016.)/.4)**2+((val(z,'phot_g_mean_mag',50)-val(x,'g'))/.22)**2
   a=min(obs,key=score);ids=a['source_id'];agree=math.sqrt(score(a))
   y=dict(source_id=x['source_id'],dr4=ids,separation=sep(x,a,2016.),metric=agree)
   for f in 'teff ra dec parallax ruwe ipd_frac_multi_peak phot_g_mean_mag phot_variable_best_class radial_velocity radial_velocity_error rv_nb_transits rv_renormalised_gof'.split():y[f+'4']=a[f]
   bgs=sorted([(sep(a,v,2011.),v['source_id'],v)for v in obs if v['source_id']!=ids and sep(a,v,2011.)<=39.])
   y['nearest4']=bgs[0][0]if bgs else 40.;y['n4']=len(bgs)
   ratios=[(s,10.**(-.4*(val(v,'phot_g_mean_mag')-val(a,'phot_g_mean_mag'))),k)for s,k,v in bgs if v['phot_g_mean_mag']]
   y['no_G8']=sum(1 for s,k,v in bgs if s<8. and not v['phot_g_mean_mag'])
   for r0 in [4,8,12,17,38]:
    y[f'f{r0}_new']=sum(f for s,f,_ in ratios if s<r0)
   y['f_weighted']=sum(f*(math.exp(-.5*(s/3.6)**2)+.0025*math.exp(-.5*(s/10.)**2))for s,f,_ in ratios)
   y['f_tess']=sum(f*math.exp(-.5*(s/18.)**2)for s,f,_ in ratios)
   y['classes']=' '.join(sorted(set(v['phot_variable_best_class']for s,k,v in bgs if s<18. and v['phot_variable_best_class'])))
   y['near_ids']=' '.join([ids]+[k for s,k,v in bgs if s<14.]);allids.update(y['near_ids'].split())
   m.append(y)
 with (D/'modern.csv').open('w')as f:
  c=csv.DictWriter(f,fieldnames=list(m[0]));c.writeheader();c.writerows(m)
 print('DR4',len(m),'new',sum(r['source_id']!=r['dr4']for r in m),'misidentification risks',sum(r['metric']>2.5 for r in m),'near',len(allids),flush=True)
 return m,sorted(allids)
def inspect():
 m,ids=match()
 extra=['teff_gspphot','radius_gspphot','mass_gspphot','radius_flame','mass_flame','lum_flame']
 fields='source_id,'+','.join(t+w for t in extra for w in ('','_lower','_upper'))
 names=','.join(r['dr4']for r in m)
 sql=f'SELECT {fields} FROM gaiadr4.ap_xp WHERE source_id IN ({names})'
 print('XP stars',len(ask(sql,'ap')),flush=True)
 for k in ['gaia_exoplanet_candidates','vari_planetary_transit','vari_eclipsing_binary']:
  for i in range(0,len(ids),165):
   sql=f'SELECT source_id FROM gaiadr4.{k} WHERE source_id IN ('+','.join(ids[i:i+165])+')'
   try:print(k,i,ask(sql,f'{k}{i}'),flush=True)
   except Exception as e:print(k,i,str(e)[:115],flush=True)
if __name__=='__main__':inspect()
