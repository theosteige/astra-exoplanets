"""Published orbit catalogue only. Request identifier, classification and period fields."""
from pathlib import Path
import json,datetime,requests,hashlib,sys
D=Path(__file__).resolve().parent/'ofir'
def get(n,url,params=None):
 p=D/n
 if p.exists():return p.read_text()
 r=requests.get(url,params=params,timeout=(8,25));print(n,r.status_code,len(r.content),r.url[:100],flush=True)
 if r.status_code==200 and len(r.content)<2_000_000:
  p.write_bytes(r.content);(D/(n+'.meta.json')).write_text(json.dumps(dict(request=r.url,received=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=hashlib.sha256(r.content).hexdigest()),indent=1)+'\n')
  return r.content.decode(errors='replace')
 return ''
def run():
 for h in ['vizier.cfa.harvard.edu','vizier.nao.ac.jp','vizier.cds.unistra.fr']:
  try:
   a=get(h+'.tsv','https://'+h+'/viz-bin/asu-tsv',{'-source':'J/A+A/555/A58','-out':'KOI,KIC,Kepler,Per,P,Period,Type,Name,Flag','-out.max':'5000'})
   print('\n'.join(t for t in a.splitlines()if any(k in t for k in ['#Column','#Table','#ERROR','2193','8282651']))[:1300])
   if '2193'in a or '8282651'in a:break
  except Exception as e:print(str(e)[:78])
if __name__=='__main__':run()
