"""Public Gaia DR4 archive photometry query. Save a validated, non-HTML response only."""
from hip_other import *
import bs4,zipfile
def epoch():
    url='https://gaia.aip.de/tap/sync'
    sql=f"SELECT TOP 1000 * FROM gaiadr4.epoch_photometry WHERE source_id={GID}"
    req=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql)
    p=P/'gaia_epochs.csv'
    if p.exists():return
    try:
        r=requests.post(url,data=req,timeout=(12,70))
        print(r.status_code,len(r.content),r.content[:80],flush=True)
        if r.ok and b'g_obs_time' in r.content[:2048]:
            x=pd.read_csv(io.BytesIO(r.content))
            assert len(x) and np.all(x.source_id==GID)
            save(p,r.content)
            save(p.with_suffix('.csv.json'),json.dumps(dict(url=url,params=req,sha256=sha(r.content),time=time.time()),indent=1).encode())
            return
        if r.content[:1]==b'<':print(bs4.BeautifulSoup(r.content,'html.parser').get_text(' ',strip=True)[:210],flush=True)
    except Exception as e:print('AIP',type(e),str(e)[:90])
    params={'ID':str(GID),'RELEASE':'Gaia DR4','DATA_STRUCTURE':'DATAMODEL_STANDARD','FORMAT':'votable','RETRIEVAL_TYPE':'EPOCH_PHOTOMETRY','USE_ZIP_ALWAYS':'true'}
    p=P/'ESA_epochs.zip'
    if p.exists():return
    try:
        r=requests.post('https://gea.esac.esa.int/data-server/data',data=params,timeout=(15,75))
        print('ESA',r.status_code,len(r.content),r.content[:60],flush=True)
        if r.ok and r.content[:2]==b'PK':
            save(p,r.content)
            save(p.with_suffix('.zip.json'),json.dumps(dict(url=r.url,params=params,sha256=sha(r.content),time=time.time()),indent=1).encode())
        elif r.content[:1]==b'<':print(bs4.BeautifulSoup(r.content,'html.parser').get_text(' ',strip=True)[:485],flush=True)
    except Exception as e:print('ESA',type(e),str(e)[:108])
if __name__=='__main__':epoch()
