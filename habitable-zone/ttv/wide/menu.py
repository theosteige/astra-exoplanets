"""Projected detection opportunities for unspent original Kepler reserve hosts, restricted to static data."""
from identity import *
import collections,itertools
R=K
def num(x,default=0.):return float(x)if x not in ['',None,'nan']else default
def field():
 old=read(D/'pairs.csv')
 x={q['KIC']:q for q in read(D/'cross.csv')}
 w={q['KIC']:q for q in read(D/'wds.csv')}
 roi=set(x)
 koi=read(R/'koi.csv.gz');known=read(R/'ps.csv.gz')
 ps=collections.defaultdict(list);anchors=collections.defaultdict(list)
 groups=collections.defaultdict(list)
 for t in koi:
  if t['kepid']not in roi:continue
  groups[t['kepid']].append(t)
  if t['koi_disposition']=='FALSE POSITIVE':continue
  if num(t['koi_duration'])>0 and num(t['koi_depth'])>0 and num(t['koi_model_snr'])>=6.:anchors[t['kepid']].append(t)
 for k,v in x.items():
  for t in known:
   if t['tic_id']=='TIC '+v['TIC']or t['gaia_dr3_id']=='Gaia DR3 '+v['GaiaDR3']:ps[k].append(t)
 out=[];roster=[]
 for q in old:
  k=q['KIC'];v=x[k];f=w.get(k,{})
  flag=[]
  if v['FlBinUnion']!='0':
   if not f:flag.append('binary')
   elif f['exclusions']or float(f['min_sep2'])<3.8:flag.append('WDS_unresolved')
  if v['FlagCMD']!='Dwarf':flag.append('CMD')
  if float(v['RUWE']or 99.)>1.3 or min(float(v['Gmag']),float(q['kepmag']))<10.25:flag.append('RUWE_or_saturation')
  if v['PhotVClass']in ['ECL','EP','ELL']:flag.append('eclipse')
  if not v['GaiaDR3']or not v['TIC']or not v['2MASS']:flag.append('identity')
  seen=sorted([num(t['koi_period']) for t in anchors[k]])
  confirmed=sum(t['koi_disposition']=='CONFIRMED'for t in anchors[k])
  if not seen or confirmed==0:flag.append('no_confirmed_anchor')
  alt=sorted(set(num(s['pl_orbper']) for s in ps[k] if s['pl_orbper']and not any(abs(num(s['pl_orbper'])/z-1.)<.002 for z in seen)))
  if alt and k!='7603200':flag.append('additional_orbit')
  if seen and min(seen)<.9:flag.append('fast')
  if any(not t['koi_duration']or not t['koi_time0bk']for t in groups[k]):flag.append('mask_incomplete')
  if not int(q['imaged']) and confirmed<2:flag.append('no_imaging')
  if float(q['prv'])>260. or float(q['sn24'])<8.2:flag.append('low_power')
  role=dict(KIC=k,name=q['kepler_name']or q['kepoi_name'],tier=q['tier'],flags=' '.join(flag),near=q['nearest'],peer=q['peer'],train=q['train'],test=q['test'],nknown=len(seen),confirmed=confirmed,anchors=' '.join(map(str,seen)),prior=' '.join(map(str,alt)),TIC=v['TIC'],Gaia=v['GaiaDR3'],tm=v['2MASS'],wds=f.get('WDS',''),sep=f.get('min_sep2',''),G=v['Gmag'],R=q['Rad'],T=q['Teff'],Pmin=q['prv'],Pmax=q['pem'],sn16=q['sn16'],sn24=q['sn24'],imaged=q['imaged'])
  out.append(role)
  if not flag:roster.append(role)
 print('eligible',len(roster),Counter((v['tier'],int(bool(v['wds'])))for v in roster),'reasons',Counter(k for x in out for k in x['flags'].split()))
 write(D/'menu.csv',out)
 print([(v['KIC'],v['name'],v['flags'])for v in out[:10]])
if __name__=='__main__':field()
