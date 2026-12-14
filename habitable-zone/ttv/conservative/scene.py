"""Record published Gaia DR3/KIC positions near 46 static pilot stars, with NO epoch measurements."""
from alignment import *
from collections import defaultdict
def prepare():
 stars=json.load((D/'cones3.json').open());x={r['KIC']:r for r in read(D/'identity.csv')}
 groups=defaultdict(list)
 def index(ra,dec):return int(float(ra)*20.),int(float(dec)*20.)
 with gzip.open(K/'ks.csv.gz','rt')as f:
  for r in csv.DictReader(f):
   p={k:r[k]for k in ['kepid','ra','dec','kepmag','st_quarters','tm_designation']}
   groups[index(p['ra'],p['dec'])].append(p)
 out=[]
 for k,items in stars.items():
  primary=items[0];same=primary['source_id']==x[k]['GaiaDR3']
  for j,v in enumerate(items):
   ra,dec=position(v,2000.);a,b=index(ra,dec)
   near=[s for i in (a-1,a,a+1)for t in (b-1,b,b+1)for s in groups[i,t]]
   candidates=sorted([(sep(v,s,2000.),s['kepid'],s)for s in near if sep(v,s,2000.)<1.5])
   hit=candidates[0][2] if candidates else {}
   if not j and (hit.get('kepid','')!=k or len(candidates)!=1):print('ambiguous',k,candidates)
   epoch=[sep(primary,v,yr)for yr in EPOCHS if 2009<=yr<=2013.5]
   distance=min(epoch);g=float(v['phot_g_mean_mag']);dmag=g-float(primary['phot_g_mean_mag'])
   diff=lambda q:float(v[q])-float(primary[q])
   pm=math.hypot(diff('pmra'),diff('pmdec')) if v['pmra']and v['pmdec']else None
   plx=diff('parallax')if v['parallax']else None
   sigma=abs(plx)/math.hypot(float(primary['parallax_error']),float(v['parallax_error'])) if plx is not None else None
   common=bool(j and pm is not None and pm<4. and sigma is not None and sigma<5.)
   flux=10.**(-.4*dmag)
   out.append(dict(host=k,matched=int(same),KIC=hit.get('kepid',''),kepmag=hit.get('kepmag',''),tm=hit.get('tm_designation',''),quarters=hit.get('st_quarters',''),nmatch=len(candidates),ks_sep=candidates[0][0]if candidates else None,science=int(j==0),GaiaDR3=v['source_id'],ra=ra,dec=dec,ra16=v['ra'],dec16=v['dec'],G=g,pmra=v['pmra'],pmdec=v['pmdec'],plx=v['parallax'],ruwe=v['ruwe'],sep_min=distance,sep_max=max(epoch),dpm=pm,delta_plx=plx,n_sigma=sigma,kinematic=int(common),deltaG=dmag,G_flux_ratio=flux,guard=int(distance<=43. or common)))
 write(D/'field.csv',out);write(D/'field_guard.csv',[v for v in out if v['guard']])
 print(len(out),'sources',sum(v['guard']for v in out),'guards',sum(bool(v['KIC'])for v in out),'KIC matches')
 for v in out:
  if v['kinematic'] or v['host']=='5080636'and v['sep_min']<43 and float(v['G'])<=16.:print(v['host'],v['KIC'],round(v['sep_min'],2),v['G'],v['kinematic'],v['quarters'])
if __name__=='__main__':prepare()
