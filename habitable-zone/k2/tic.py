"""Cross-check approximate stellar priors with TIC metadata only. Never retrieve TESS cadences here."""
from acquire import *
from urllib.parse import urlencode
from prep import get
URL='https://mast.stsci.edu/api/v0/invoke?'
def qry(ids,cols='*',service='Mast.Catalogs.Filtered.Tic.Rows'):
 q=dict(service=service,params=dict(columns=cols,filters=[dict(paramName='ID',values=[str(i)for i in ids])]),format='json',pagesize=2000,page=1)
 return URL+urlencode(dict(request=json.dumps(q,separators=(',',':'))))
COLUMNS='ID,version,TWOMASS,GAIA,ra,dec,pmRA,pmDEC,plx,e_plx,Jmag,Kmag,GAIAmag,Tmag,Teff,e_Teff,logg,rad,e_rad,mass,e_mass,lumclass,lum,e_lum,d,e_d,ebv,contratio,disposition,duplicate_id,TeffFlag,gaiabp,gaiarp,gaiaqflag,splists'
def allstars():
 tab=sample();ids=list(dict.fromkeys(int(x.tid)for x in tab.values()if x.tid))
 d={};s=[]
 for i in range(0,len(ids),175):
  part=ids[i:i+175];p=f'tic/page{i//175:02d}.raw'
  b=get(p,qry(part,COLUMNS)); 
  if not b:continue
  dat=json.loads(b)
  if dat.get('status')!='COMPLETE':
   print(str(dat)[:200],flush=True);break
  q=json.loads((A/(p+'.json')).read_text())
  if not all(int(z['ID'])in part for z in dat['data']):raise ValueError('TIC returned invalid IDs')
  print('page',i,len(part),len(dat['data']),flush=True)
  s.append(q)
  for z in dat['data']:d[int(z['ID'])]=z
  time.sleep(.6)
 f=Path('tmp/stellar.csv')
 with f.open('w')as out:
  wr=csv.DictWriter(out,fieldnames=['epic']+COLUMNS.split(','),lineterminator='\n',extrasaction='ignore')
  wr.writeheader()
  for r in tab.values():
   if r.tid and int(r.tid)in d:wr.writerow(dict(epic=r.epic,**d[int(r.tid)]))
 Path('tmp/tic_sources.json').write_text(json.dumps(s,indent=2)+'\n')
 print('unique',len(d),'of',len(ids))
if __name__=='__main__':allstars()
