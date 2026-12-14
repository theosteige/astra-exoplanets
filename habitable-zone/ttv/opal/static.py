"""Public all-target stellar catalog summary only. No time series, coordinates for measurement or apertures."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib,requests,io,gzip
D=Path(__file__).resolve().parent
def clock():return datetime.now(timezone.utc).isoformat()
def acquire():
 dest=D/'colors.tsv.gz';rec=D/'colors.json'
 keys='KIC,GaiaDR3,TIC,2MASS,plxc,e_plxc,Gmag,BP-RP,G0MAG,BP-RP0,ExtA0,FlagCMD,ProbCMD,RUWE,FlRVvar,FlNSS,FlEBKepler,FlEBGaia,FlGaiaVarBin,FlWDS,FlBinUnion,FlPhotVar,_RA,_DE'
 url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
 params={'-source':'J/A+A/696/A243/tablea1','-out':keys,'-out.max':150000,'BP-RP':'>1.52'}
 if rec.exists():
  v=json.loads(rec.read_text());assert v['params']==params;data=gzip.decompress(dest.read_bytes());assert hashlib.sha256(data).hexdigest()==v['sha256'];return data
 requested=clock()
 with requests.get(url,params=params,stream=True,timeout=(9,145))as r:
  r.raise_for_status();f=io.BytesIO()
  for z in r.iter_content(131072):
   if f.tell()+len(z)>32000000:raise ValueError('excess bytes')
   f.write(z)
  data=f.getvalue();assert b'#ERROR'not in data and b'GaiaDR3' in data and len(data)>500000
  v=dict(params=params,url=r.url,requested=requested,received=clock(),sha256=hashlib.sha256(data).hexdigest(),bytes=len(data))
 assert not dest.exists()
 dest.write_bytes(gzip.compress(data,mtime=0))
 with rec.open('x')as s:print(json.dumps(v,indent=1),file=s)
 return data
if __name__=='__main__':
 result=acquire();print(len(result),len(result.splitlines()),clock())
