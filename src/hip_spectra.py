"""Public archive metadata only. Archive coverage for candidate HIP 8152."""
from hip_ground import *
from astropy.io.votable import parse_single_table
from astropy.io import fits
SP=INSP=P/'spectra'
SP.mkdir(exist_ok=True,parents=True)
def adql(service,key,query):
    url=f'https://{service}.ipac.caltech.edu/TAP/sync'
    f=SP/(key+'.csv')
    if f.exists():return pd.read_csv(f)
    resp=requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=(16,75))
    print(key,resp.status_code,len(resp.content),resp.content[:142],flush=True)
    if resp.ok and resp.content.lstrip()[:1]!=b'<' and len(resp.content):
        a=pd.read_csv(io.BytesIO(resp.content))
        if len(a.columns)>1 or a.columns[0].lower() in ['table_name','column_name']:
            save(f,resp.content)
            save(f.with_suffix('.csv.json'),json.dumps(dict(url=resp.url,sha256=sha(resp.content),time=time.time()),indent=1).encode())
            return a
    print(resp.content[-265:],flush=True)
def neid():
    for lev in [2,1,0]:
        k=f'neidl{lev}'
        q=f"SELECT TOP 1000 * FROM {k} WHERE qrad BETWEEN 26.16 AND 26.26 AND qdecd BETWEEN -18.46 AND -18.34"
        a=adql('neid',k,q)
        if a is not None:print(k,a.shape,flush=True)
def koa():
    a=adql('koa','koa_tables','SELECT table_name FROM TAP_SCHEMA.tables')
    if a is not None:print([k for k in a.iloc[:,0] if 'kpf' in k.lower() or 'hires' in k.lower()],flush=True)
def eso(i=0):
    aa=pd.read_csv('ref/eso_hip8152.csv')
    f=aa[aa.instrument_name=='ESPRESSO'].iloc[i]
    dest=SP/f'eso_link_{i}.xml'
    if dest.exists():content=dest.read_bytes()
    else:
        r=requests.get(f.access_url,timeout=(16,170))
        print('ESO',r.status_code,len(r.content),r.content[:99],flush=True)
        if not r.ok:return
        content=r.content
    tbl=parse_single_table(io.BytesIO(content)).to_table().to_pandas()
    save(dest,content)
    print(tbl[['access_url','description','semantics','content_type','content_length']].to_string(index=False,max_colwidth=95)[:1900],flush=True)
    return tbl
if __name__=='__main__':
    print(parallel(lambda f:f(),[neid,koa,eso],3))


def koasearch():
    for ins in ['koa_kpf','koa_hires','koa_reduced_data']:
        meta=adql('koa',ins+'_cols',f"SELECT column_name, datatype, description FROM TAP_SCHEMA.columns WHERE table_name='{ins}'")
        if ins=='koa_reduced_data':continue
        fields='koaid,date_obs,utdatetime,koaimtyp,datlevel,progid,ra,dec,object,targname,exptime,propint'
        if ins=='koa_hires':fields+=',iodcon,iodin,iodout'
        q=f'SELECT TOP 2000 {fields} FROM {ins} WHERE ra BETWEEN 26.16 AND 26.26 AND dec BETWEEN -18.46 AND -18.34'
        z=adql('koa',ins+'_epochs',q)
        if z is None or z.empty:continue
        z['year']=z.date_obs.str[:4]
        print(ins,z.shape,flush=True)
        print(z.groupby(['year','koaimtyp','object'],dropna=False).size().tail(22).to_string(),flush=True)
if __name__=='__main__':koasearch()

