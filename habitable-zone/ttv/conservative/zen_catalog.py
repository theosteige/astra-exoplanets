"""Public stellar catalog only. One streamed pass, retaining only the registered static identities."""
from pathlib import Path
import requests,csv,datetime,json,hashlib,time
D=Path(__file__).resolve().parent
FILE='GodoyRivera25_TableA1.csv';URL='https://zenodo.org/records/14774100/files/'+FILE+'?download=1'
MD5='5ac8f37af4661843992a9de9606c50a6';SIZE=84500906
RENAME={'parallax_corrected':'plxc','sigma_parallax_corrected':'e_plxc','G':'Gmag','BPmRP':'BP-RP','M_G_0':'G0MAG','BPmRP_0':'BP-RP0','sigma_M_G_0':'e_G0MAG','sigma_BPmRP_0':'e_BP-RP0','extinction_A0':'ExtA0','flag_CMD':'FlagCMD','Probability_CMD':'ProbCMD','flag_quality_cuts':'FlQualcuts','flag_RUWE':'FlRUWE','flag_RVvariable':'FlRVvar','flag_NSS':'FlNSS','flag_EB_Kepler':'FlEBKepler','flag_EB_Gaia':'FlEBGaia','flag_Gaia_Variable_Binaries':'FlGaiaVarBin','flag_WDS':'FlWDS','flag_Binary_Union':'FlBinUnion','flag_photometric_variability':'FlPhotVar','photometric_variability_class':'PhotVClass'}
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def adapt():
 ledger=json.loads((D/'zenodo.json').read_text());src=D/'static/godoy.csv'
 assert sha(src)==ledger['subset']and ledger['md5']==MD5 and ledger['size']==SIZE and ledger['rows']==196762
 with src.open()as f:
  data=[{RENAME.get(k,k):v.strip() for k,v in x.items()if k in RENAME or k in ('KIC','TIC','2MASS','GaiaDR3','RUWE')}for x in csv.DictReader(f)]
 print('KIC rows',len(data),'flags',set(q['FlagCMD']for q in data),set(q['FlBinUnion']for q in data))
 with (D/'cross.csv').open('w')as f:
  w=csv.DictWriter(f,list(data[0]));w.writeheader();w.writerows(data)
def run():
 import shutil
 assert shutil.disk_usage(D).free>10.5*2**30
 time.sleep(1.15)
 p=D/'static/godoy.csv';m=D/'zenodo.json';assert not p.exists()and not m.exists()
 ids={q['KIC'].encode()for q in csv.DictReader((D/'pairs.csv').open())};assert len(ids)==46
 assert sha(D/'pairs.csv')=='998c97133388b21a11801fcdfd8d8c2d4337a645eae2bd670a303a803d42c038'
 h=hashlib.md5();g=hashlib.sha256();n=0;count=0;start=utc();rows=[];buf=b'';found=set()
 with requests.get(URL,headers={'Accept-Encoding':'identity'},stream=True,timeout=(12,100),allow_redirects=False)as response:
  assert response.status_code==200 and not response.headers.get('Content-Encoding')and not response.headers.get('Content-Range'),(response.status_code,response.headers.get('Content-Range'))
  for chunk in response.iter_content(262144):
   n+=len(chunk);assert n<=SIZE
   h.update(chunk);g.update(chunk);lines=(buf+chunk).split(b'\n');buf=lines.pop()
   for raw in lines:
    key=raw.partition(b',')[0]
    if key==b'KIC':rows.append(raw);continue
    if not key:continue
    count+=1
    if key in ids:rows.append(raw);found.add(key)
   time.sleep(.017)
  if buf.strip():
   count+=1;key=buf.partition(b',')[0]
   if key in ids:rows.append(buf);found.add(key)
 assert n==SIZE and h.hexdigest()==MD5 and len(rows)==len(found)+1,(n,h.hexdigest(),len(rows))
 print('digest',n,count,h.hexdigest(),len(found),'missing',ids-found,flush=True)
 p.write_bytes(b'\n'.join(rows)+b'\n')
 m.write_text(json.dumps(dict(url=URL,doi='10.5281/zenodo.14774100',role='Published static stellar summaries only, no epoch measurements',size=n,rows=count,md5=h.hexdigest(),sha256=g.hexdigest(),begin=start,end=utc(),matched=len(found),missing=[v.decode()for v in sorted(ids-found)],subset=sha(p)),indent=1)+'\n')
if __name__=='__main__':
 if not (D/'zenodo.json').exists():run()
 adapt()
