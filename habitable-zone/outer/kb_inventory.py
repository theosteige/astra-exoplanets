"""Catalog-only K2 host overlap report. No light curves or files in reserved areas are read."""
import csv,gzip,math,json,os,re,collections,hashlib,datetime
from pathlib import Path
from overlap import read,digest
OUT=Path('kbridge')
ARCH=Path('../k2/archive')
K2=[Path('../k2/design')/i/'sample.csv'for i in ('','external','blocked')]
OTHERS=['../astra-exoplanets/habitable-zone/kepler/roster.csv.gz','../survey/stars.csv','../survey/hybrid/stars.csv.gz','../ffi/cohort.csv']
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def names(x):return re.sub(r'\D','',str(x).split()[-1])if str(x).strip()else''
def num(*args):
 for v in args:
  try:
   if v and math.isfinite(float(v)):return float(v)
  except (ValueError,TypeError):pass
 return float('nan')
def write(f,ls,keys=None):
 p=OUT/f;p.parent.mkdir(exist_ok=True,parents=True)
 with p.open('w',newline='')as h:
  w=csv.DictWriter(h,fieldnames=keys or list(ls[0]));w.writeheader();w.writerows(ls)
def periods(teff,rad,mass):
 t=teff-5780.
 def p(coeff):
  s=sum(x*t**k for k,x in enumerate(coeff))
  return 365.2568983*(rad*rad*(teff/5772.)**4/s)**.75/math.sqrt(mass)
 return [p(c)for c in [[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],[1.107,1.332e-4,1.580e-8,-8.308e-12,-1.931e-15],[.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],[.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]]]
def run():
 OUT.mkdir(exist_ok=True);assert not (OUT/'roster.json').exists()
 reference=Path(os.environ['K2_REF_DIR']);data=reference/'k2.dat'
 assert digest(data)==json.loads((reference/'k2.json').read_bytes())['sha256']
 rows=read(data);cat=collections.defaultdict(list);gaia=collections.defaultdict(set)
 for r in rows:
  eid=names(r['epic_hostname'])
  if len(eid)!=9:continue
  cat[eid].append(r)
  for key in ['gaia_dr2_id','gaia_dr3_id','gaia_dr4_id']:
   a=names(r.get(key,''))
   if a:gaia[eid].add(a)
 visits=collections.defaultdict(dict);cross=collections.defaultdict(set)
 m=ARCH/'nasa_k2.csv';z=ARCH/'k2ticxmatch_20210831.csv.gz'
 for file in (m,z):
  origin=json.loads(Path(str(file)+'.json').read_bytes());assert digest(file)==origin['sha256']
 with m.open()as h:
  for r in csv.DictReader(h):
   if r['epic_number']in cat and r['k2_campaign_str'].isdigit() and 1<=int(r['k2_campaign_str'])<=19 and int(r['k2_campaign_str'])!=9:visits[r['epic_number']][int(r['k2_campaign_str'])]=r
 with gzip.open(z,'rt')as h:
  for r in csv.DictReader(h):
   if r['epic']in cat and r['tid'].isdigit():cross[r['epic']].add(r['tid'])
 previous={r['tic']:r for r in read('target_list.csv')}
 used=set()
 for path in ['prospective/clocks.csv','deeper/prospective/clocks.csv','speculoos/clocks.csv','late/prospective/clocks.csv']:
  used.update(r['tic']for r in read(path))
 candidates={};n0=collections.Counter()
 for e,series in cat.items():
  pos=[r for r in series if r['disposition']in ('CONFIRMED','CANDIDATE')]
  if not pos or not visits[e]:continue
  a=max(pos,key=lambda r:(r['disposition']=='CONFIRMED',r['default_flag']=='1',bool(r['st_rad'] and r['st_teff'])))
  tids=cross[e]|{names(r['tic_id'])for r in series if r['tic_id']}
  if len(tids)!=1:continue
  t=next(iter(tids));v=visits[e][min(visits[e])];orig=previous.get(t,{})
  ra,dec=num(a['ra'],orig.get('ra')),num(a['dec'],orig.get('dec'))
  Teff=num(a['st_teff'],orig.get('teff'),v['k2_teff']);rad=num(a['st_rad'],orig.get('rad'),v['k2_rad'])
  mstar=num(a['st_mass'],orig.get('mass'),v['k2_mass']);approx=not .07<=mstar<=1.1
  if approx:mstar=rad
  mag=num(a['sy_kepmag'],v['k2_kepmag']);tm=num(a['sy_tmag'],orig.get('tmag'))
  n0['hosts']+=1
  if not (2600<=Teff<=4900 and .085<=rad<=.86 and math.isfinite(ra+dec) and mag<=17.):continue
  inner,gh,mg,outer=periods(Teff,rad,mstar)
  if inner>130.:continue
  n0['physical']+=1
  candidates[e]=dict(epic=e,tic=t,host=a['pl_name'],status=a['disposition'],ra=ra,dec=dec,gaia=' '.join(sorted(gaia[e])),kepmag=mag,tmag=tm,rad=rad,mass=mstar,mass_proxy=approx,teff=Teff,pmin=inner,pgh=gh,pmg=mg,pmax=outer,camps=' '.join(map(str,sorted(visits[e]))),nprior=len(set(y['epic_candname']for y in pos)),in_survey=t in previous,older_test=t in used)
 potential=collections.defaultdict(list);bytic=collections.defaultdict(list);byg=collections.defaultdict(list)
 for k,r in candidates.items():
  potential[math.floor(r['dec'])].append(k);bytic[r['tic']].append(k)
  for g in gaia[k]:byg[g].append(k)
 overlap=[];stat={}
 for file in K2+list(map(Path,OTHERS)):
  with (gzip.open(file,'rt') if file.suffix=='.gz'else file.open())as h:
   count=0
   for row in csv.DictReader(h):
    count+=1;key=row.get('epic',row.get('KIC',row.get('tic',row.get('source_id'))))
    ra=num(row.get('ra16'),row.get('ra'),row.get('_RA'));dec=num(row.get('dec16'),row.get('dec'),row.get('_DE'))
    st={key}if row.get('epic')in candidates else set()
    st.update(bytic.get(row.get('tid',row.get('tic')),[]));st.update(byg.get(row.get('Gaia',row.get('source_id')),[]))
    buf=105.+.027*math.hypot(num(row.get('pmra'),'0'),num(row.get('pmdec'),'0'))
    if math.isfinite(ra+dec):
     for band in [math.floor(dec)+j for j in (-1,0,1)]:
      for e in potential[band]:
       r=candidates[e];sep=3600*math.hypot(math.remainder(r['ra']-ra,360.)*math.cos(math.radians((dec+r['dec'])/2)),r['dec']-dec)
       if sep<buf:st.add(e)
    for e in st:
     r=candidates[e];sep=3600*math.hypot(math.remainder(r['ra']-ra,360.)*math.cos(math.radians((dec+r['dec'])/2)),r['dec']-dec) if math.isfinite(ra+dec)else None
     overlap.append(dict(epic=e,tic=r['tic'],host=r['host'],catalog=str(file),other=key,sep_arcsec=round(sep,4)if sep!=None else'',match_epic=e==row.get('epic'),match_tic=r['tic']==row.get('tid',row.get('tic')),match_gaia=row.get('Gaia',row.get('source_id'))in gaia[e]))
   stat[str(file)]={'rows':count,'sha256':digest(file)}
 bad={x['epic']for x in overlap}|{'212609826'}
 accepted=[r for k,r in candidates.items()if k not in bad and not r['older_test']]
 accepted.sort(key=lambda r:(r['status']!='CONFIRMED',r['pmin'],r['kepmag']))
 write('inventory.csv',list(candidates.values()));write('overlaps.csv',overlap)
 if accepted:write('eligible.csv',accepted)
 n0.update(excluded=len(bad&set(candidates)),eligible=len(accepted),confirmed=sum(r['status']=='CONFIRMED'for r in accepted),repeated=sum(' 'in r['camps']for r in accepted),prior_survey=sum(r['in_survey']for r in accepted))
 sources={'k2pandc':json.loads((reference/'k2.json').read_bytes())}
 for file in (m,z):sources[file.name]=json.loads(Path(str(file)+'.json').read_bytes())
 doc=dict(utc=now(),counts=dict(n0),catalogs=stat,public=sources,files={str(OUT/f):digest(OUT/f)for f in ['inventory.csv','overlaps.csv','eligible.csv']})
 (OUT/'inventory.json').write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')
 print(n0,collections.Counter(x['catalog']for x in overlap),flush=True)
 print('named',[(r['host'],r['camps'])for r in accepted if r['status']=='CONFIRMED'][:23],flush=True)
if __name__=='__main__':run()
