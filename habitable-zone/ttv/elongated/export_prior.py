"""Extract KIC and Gaia cross-identifications only, using snapshots of public KOI, PS and TCE lists."""
from identity import *
def run():
 cat={v['KIC']:v for v in read(D/'cross.csv')}
 ids={v['KIC']:v for v in read(D/'pairs.csv')}
 cones=json.loads((D/'cones.json').read_text())
 names=[]
 for k in ids:
  z=cat[k];v=ids[k]
  names.append(dict(KIC=k,dr4=cones[k][0]['source_id'],TIC=z['TIC'],GaiaDR3=z['GaiaDR3'],tm_designation=v['tm'],**{'2MASS':z['2MASS']}))
 write(D/'identities.csv',names)
 kois=[v for v in read(K/'koi.csv.gz')if v['kepid']in ids]
 tce=[v for v in read(K/'tce.csv.gz')if v['kepid']in ids]
 planets=read(K/'ps.csv.gz')
 ps=[]
 for v in names:
  k=v['KIC'];star=ids[k]
  for p in planets:
   flag=p['tic_id'].split(' ')[-1]==v['TIC']or p['gaia_dr3_id'].split(' ')[-1]in (v['dr4'],v['GaiaDR3'])
   if p['ra']and p['dec']and not flag:
    if abs(float(p['dec'])-float(star['dec']))<.01:
     flag=math.hypot((float(star['ra'])-float(p['ra']))*math.cos(math.radians(float(star['dec']))),float(star['dec'])-float(p['dec']))<8./3600.
   if flag:ps.append(dict(KIC=k,**p))
 for name,data in [('kois',kois),('tce',tce),('ps',ps)]:write(D/(name+'.csv'),data);print(name,len(data))
 for t in tce:
  if not any(t['kepid']==r['kepid']and abs(float(t['tce_period'])/float(r['koi_period'])-1.)<.002 for r in kois):
   print('additional TCE',t['kepid'],t['tce_period'],t['tce_time0bk'])
 for t in ps:
  if not any(t['KIC']==r['kepid']and abs(float(t['pl_orbper'])/float(r['koi_period'])-1.)<.002 for r in kois):print('additional published',t['KIC'],t['pl_name'],t['pl_orbper'])
 sources={p.name:dict(sha256=digest(p.read_bytes()),meta=json.loads(Path(str(p)+'.meta').read_text()))for p in [K/n for n in ('ps.csv.gz','koi.csv.gz','tce.csv.gz','ks.csv.gz','input.tsv.gz','tempered.tsv.gz')]}
 save(D/'archive_meta.json',sources)
if __name__=='__main__':run()
