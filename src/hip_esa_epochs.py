"""Serial, small public Gaia DR4 DataLink requests. No API token used.
Use the documented Gaia.load_data form. Cache only valid archive products.
"""
from hip_other import *
import zipfile,sys
from bs4 import BeautifulSoup
URL='https://gea.esac.esa.int/data-server/data'
def delivery(key,fmt='fits',method='post',timeout=310):
    assert key in ['EPOCH_PHOTOMETRY','EPOCH_PHOTOMETRY_CCD','EPOCH_IMAGE','EPOCH_ASTROMETRY','EPOCH_PARAMETERS_RVS_SINGLE']
    p=P/(key+'_'+fmt+'.zip')
    if p.is_file():return
    args=dict(VALID_DATA='false',ID=str(GID),RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT=fmt,RETRIEVAL_TYPE=key,USE_ZIP_ALWAYS='true')
    print('start',time.time(),key,fmt,method,flush=True)
    try:
        opts=({'data':args} if method=='post' else {'params':args})
        r=requests.request(method,URL,timeout=(20,timeout),**opts)
        buf=r.content
        print('done',time.time(),r.status_code,len(buf),r.headers.get('content-type'),flush=True)
        if r.ok and buf[:2]==b'PK':
            z=zipfile.ZipFile(io.BytesIO(buf))
            files=z.namelist()
            print('entries',len(files),files[:2],flush=True)
            if len(files)>0 and any((str(GID) in k or k.endswith(('.fits','.xml','.csv','.ecsv'))) for k in files) and z.testzip() is None:
                save(p,buf)
                save(p.with_suffix('.zip.json'),json.dumps(dict(url=URL,method=method,params=args,time=time.time(),sha256=sha(buf),length=len(buf),files=files),indent=1).encode())
            else:print('not used',z.read(files[0])[:200] if files else 'empty')
        else:
            print('service message',' '.join(BeautifulSoup(buf[:6000],'html.parser').stripped_strings).split('Cannot process request')[0][:250],flush=True)
            if r.status_code in [429,503]:return False
    except Exception as e:print(key,str(e)[:160],flush=True)
    return True
if __name__=='__main__':
    for x in sys.argv[1:]:
        if delivery(*x.split(':')) is False:break

