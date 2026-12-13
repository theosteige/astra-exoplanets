"""Independent searches for photometry from Gaia DR4 and CHEOPS public services."""
from hip_other import *
from astropy.coordinates import SkyCoord,Angle
def cone():
    from dace_query.dace import DaceClass
    from dace_query.cheops.cheops import CheopsClass
    from dace_query.photometry.photometry import PhotometryClass
    d=DaceClass(dace_rc_config_path=Path('ref/anonymous'))
    cc=SkyCoord(26.209253,-18.401384,unit='deg')
    for label,c,deg in [('cheops',CheopsClass,.28),('dacephot',PhotometryClass,.01)]:
        name=P/(label+'.csv')
        if name.exists():continue
        try:
            q=c(dace_instance=d).query_region(sky_coord=cc,angle=Angle(deg,unit='deg'),output_format='pandas')
            print(label,q.shape,q.columns.to_list()[:8],flush=True)
            save(name,q.to_csv(index=False).encode())
            save(name.with_suffix('.csv.json'),json.dumps(dict(time=time.time(),service=label,ra=cc.ra.deg,dec=cc.dec.deg,radius=deg,n=len(q),sha256=sha(name.read_bytes())),indent=1).encode())
        except Exception as ex:print(label,str(ex)[:160],flush=True)
def phot_esa(product):
    p=P/(product+'.zip')
    if p.exists():return
    # Form request as on astroquery.gaia.Gaia.load_data
    params={'ID':str(GID),'RELEASE':'Gaia DR4','DATA_STRUCTURE':'DATAMODEL_STANDARD','FORMAT':'votable','RETRIEVAL_TYPE':product,'USE_ZIP_ALWAYS':'true'}
    try:
        r=requests.post('https://gea.esac.esa.int/data-server/data',data=params,timeout=(10,80))
        print(product,r.status_code,len(r.content),r.content[:65],flush=True)
        if r.ok and r.content[:2]==b'PK':
            save(p,r.content)
            save(p.with_suffix('.zip.json'),json.dumps(dict(url=r.url,sha256=sha(r.content),params=params,time=time.time()),indent=1).encode())
    except Exception as e:print(product,repr(e)[:155],flush=True)
def online():
    for url in ['https://gaia.aip.de/tap/availability','https://gea.esac.esa.int/data-server/data','https://gea.esac.esa.int/tap-server/tap/availability','https://emds.esac.esa.int/service/tap/availability']:
        try:
            r=requests.get(url,timeout=(8,20))
            print(url,r.status_code,len(r.content),r.content[:65],flush=True)
        except Exception as e:print(url,str(e)[:120],flush=True)
if __name__=='__main__':
    print(parallel(lambda f:f(),[cone,lambda:phot_esa('EPOCH_PHOTOMETRY'),online],2))
