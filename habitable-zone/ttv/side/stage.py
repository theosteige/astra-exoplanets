"""Revisit moderately blended KBonus-BKG directions using catalog astrometry only."""
from pathlib import Path
import math,csv,json,hashlib,gzip,sys
D=Path(__file__).resolve().parent;B=D.parent/'bonus'
sys.path.append(str(B));sys.path.append(str(D.parent))
import modern
from matches import sep,point,val
from pages import save,load,sha,stamp
from collections import Counter
A=D/'gaia';A.mkdir(exist_ok=True);modern.A=A
def digest(p):return sha(p.read_bytes())
def base():
 with gzip.open(B/'study.csv.gz','rt')as f:rows=list(csv.DictReader(f))
 active=list(csv.DictReader((B/'roster.csv').open()))
 ids=set()
 for r in active:ids.update([r['KIC'],r['donor']])
 p=[x for x in rows if x['survey']=='background'and x['base']=='True' and x['KIC']not in ids and x['donor']not in ids and
    (4.1<val(x,'nearest')<=8.65)and (4.8<val(x,'ks_sep')<=14.) and val(x,'reach')<3.12 and val(x,'pfrac')>=.22 and val(x,'k_bg')<2.5]
 # Assess all 2000-style donor positions alongside Gaia target coordinates.
 needed={r['donor']for r in active+p}
 path=D.parent.parent/'refs/kepler/ks.csv.gz'
 with gzip.open(path,'rt')as f:
  ks={r['kepid']:r for r in csv.DictReader(f)if r['kepid'] in needed}
 old=active+[ks[x['donor']]for x in active if x['donor']in ks]
 chosen=[]
 for r in sorted(p,key=lambda r:val(r,'reach')):
  donor=ks[r['donor']];d=min(sep(x,y,2016.)for x in [r,donor]for y in old)
  if d<150.:continue
  r.update(donor_ra=donor['ra'],donor_dec=donor['dec'],donor_tm=donor['tm_designation'],prev_bonus=d)
  chosen.append(r)
 assert any(v['KIC']=='5689121'for v in chosen)
 for path,v in load(B/'guards.json').items():assert digest(D.parent/path)==v['sha256'],path
 return chosen
def cones(rows):
 # Disjoint from discovery receipts. Only Gaia catalog astrometry and summary flags.
 columns=load(B/'modern/cone000.meta.json')['sql'].split(' WHERE ')[0]
 assert columns.endswith('gaiadr4.gaia_source')
 found={}
 for i in range(0,len(rows),12):
  g=rows[i:i+12]
  clause=' OR '.join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(r['ra']):.7f},{float(r['dec']):.7f},0.0100))"for r in g)
  w=modern.ask(columns+' WHERE '+clause,'cone%03d'%i);assert len(w)<5000
  for v in w:found[v['source_id']]=v
 return found
def match(rows,c):
 results=[]
 for r in rows:
  score=lambda z:(sep(r,z,2016.)/.4)**2+((val(z,'phot_g_mean_mag',50)-val(r,'g'))/.22)**2
  x=min(c.values(),key=score);k=x['source_id']
  org=dict(ra=r['donor_ra'],dec=r['donor_dec'])
  donor=lambda z:(sep(z,org,2000.)/1.)**2+((val(z,'phot_g_mean_mag',50)-val(r,'donor_kp'))/.52)**2
  d=min(c.values(),key=donor);u=d['source_id']
  seen=[v for v in c.values()if min(sep(v,x,2011.),sep(v,d,2011.))<=20.]
  sid=sorted(v['source_id']for v in seen)
  assert k!=u and k in sid and u in sid
  eras=[2000.,2009.4,2011.4,2013.4,2017.5,2026.95]
  ne=min(sep(v,x,t)for t in eras[1:4] for v in seen if v['source_id']!=k)
  dp=[sep(d,x,t)for t in eras]
  # Pixel scene crowding uses Gaia G as a proxy. Donor-to-star Kp from NASAs Q1-17 catalog and preliminary stellar model.
  kmag=val(r,'kp_est');dk=val(r,'donor_kp')-kmag
  bg=[]
  for v in seen:
   if v['source_id']==k:continue
   a=sep(v,x,2011.);fl=10.**(-.4*(val(v,'phot_g_mean_mag',val(x,'phot_g_mean_mag'))-val(x,'phot_g_mean_mag')))
   bg.append(dict(id=v['source_id'],distance=a,ratio=fl,psf=fl*(math.exp(-.5*(a/3.6)**2)+.0025*math.exp(-.5*(a/10.)**2)),var=v['phot_variable_best_class'],known=bool(v['phot_g_mean_mag'])))
  bg.sort(key=lambda v:v['distance'])
  f=sum(u['psf']for u in bg)
  rec=dict(KIC=r['KIC'],source_id=r['source_id'],dr4=k,donor=r['donor'],donor4=u,near_ids=sid,coord_score=math.sqrt(score(x)),donor_score=math.sqrt(donor(d)),x=x,d=d,nearest=ne,eras=eras,dsep=dp,
   dk=dk,donor_ratio_kp=10.**(-.4*dk),weighted_g=f,pm=math.hypot(val(x,'pmra'),val(x,'pmdec')),pm_d=math.hypot(val(d,'pmra'),val(d,'pmdec')),others=bg)
  results.append(rec)
 return results
def cols(rows):
 ids=sorted({u['dr4']for u in rows})
 extra=['teff_gspphot','radius_gspphot','mass_gspphot','radius_flame','mass_flame','lum_flame']
 fields='source_id,'+','.join(t+w for t in extra for w in ('','_lower','_upper'))
 sql=f'SELECT {fields} FROM gaiadr4.ap_xp WHERE source_id IN ('+','.join(ids)+')'
 print('AP',len(modern.ask(sql,'ap')),flush=True)
 near=sorted({k for r in rows for k in r['near_ids']})
 for k in ['gaia_exoplanet_candidates','vari_planetary_transit','vari_eclipsing_binary']:
  for i in range(0,len(near),168):
   sql=f'SELECT source_id FROM gaiadr4.{k} WHERE source_id IN ('+','.join(near[i:i+168])+')'
   print(k,i,modern.ask(sql,f'{k}{i}'),flush=True)
def run():
 x=base()
 print('Directions',len(x),'prior',sum(v['KIC']=='5689121'for v in x),flush=True)
 c=cones(x);scenes=match(x,c)
 p=D/'scenes.json'
 if p.exists():assert load(p)==scenes
 else:save(p,scenes)
 for r,f in zip(x,scenes):print(r['KIC'],round(float(r['reach']),2),round(f['coord_score'],1),round(f['donor_score'],1),round(f['nearest'],2),round(f['dsep'][2],2),round(f['dk'],2),round(f['weighted_g'],2),flush=True)
 cols(scenes)
if __name__=='__main__':run()
