"""Small target-specific prior-art checks on public metadata only."""
from prep import *
from urllib.parse import urlencode
import csv,io
def lookup(epic,tic):
 out=Path('records')/str(epic)
 tap='https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'
 urls=dict(toi=tap+urlencode(dict(query=f'select tid,toi,pl_orbper,pl_tranmid from toi where tid={tic}',format='csv')),
  ps=tap+urlencode(dict(query=f"select pl_name,pl_orbper,tic_id from ps where tic_id='TIC {tic}'",format='csv')),
  k2=tap+urlencode(dict(query=f"select pl_name,epic_hostname,pl_orbper from k2pandc where epic_hostname='EPIC {epic}'",format='csv')),
  fop=f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json',fop_page=f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}')
 summary={}
 for key,url in urls.items():
  b=get(out/(key+'.raw'),url)
  if not b:continue
  q=json.loads((ARCH/out/(key+'.raw.json')).read_text())
  if key in ('k2','ps','toi'):
   q['rows']=list(csv.DictReader(io.StringIO(b.decode())))
   print(key,str(q['rows'])[:160])
  if key=='fop':
   a=json.loads(b);print(a.get('basic_info',{}))
   q['aliases']=a.get('basic_info',{}).get('star_names')
   q['parameters']=[{k:z.get(k)for k in ('per','epoch','ptag','pdate')}for z in a.get('planet_parameters',[])]
   q['files']=[{k:z.get(k)for k in ('fid','fname','ftag','ftype','fdate')}for z in a.get('files',[])]
   print(q['parameters'][:8]);print(q['files'][:5]);print([(k,len(a[k]))for k in a if hasattr(a[k],'__len__')and len(a[k])])
  summary[key]=q
  time.sleep(.7)
 (ARCH/out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
if __name__=='__main__':lookup(*map(int,sys.argv[1:]))
