"""Post-registration public data pulls for one star. Preserve gaps and raw receipts."""
from epic211_archive import *
ARCH=R
SRC=RAW/"extra"
LOCK=PLAN
file_sha=sha
save=put
from concurrent.futures import ThreadPoolExecutor
from astrometric_field import END
import requests,io,zipfile,csv,time
from urllib.parse import urlencode
SPACE='https://asassn-v3.ifa.hawaii.edu/v3/'
def get(key,base,params=None,post=False,timeout=110):
    conf=check()
    p=SRC/key;m=p.with_suffix(p.suffix+'.meta')
    if p.exists()and m.exists():
        h=json.loads(m.read_bytes())
        assert h['request']==[base,params,post] and h['sha256']==file_sha(p) and h['start']>conf['utc']
        return p.read_bytes()
    p.parent.mkdir(exist_ok=True,parents=True)
    start=now()
    opts={'data':params} if post else {'params':params}
    h=dict(start=start,forecast=file_sha(LOCK),request=[base,params,post])
    try:
        r=requests.request('POST'if post else 'GET',base,timeout=(15,timeout),**opts)
        b=r.content;h.update(status=r.status_code,url=r.url,bytes=len(b))
        if r.status_code>=400 and b.startswith((b'<',b'Error')):
            import re
            h['message']=' '.join(re.sub('<[^>]*>', ' ', b[:1800].decode('utf-8',errors='replace')).split())[:360]
        r.raise_for_status()
        if p.suffix=='.json':json.loads(b)
        elif p.suffix=='.zip':
            with zipfile.ZipFile(io.BytesIO(b))as z:
                assert z.testzip()is None
                h['members']=z.namelist()
                if not h['members']:raise IOError('empty zip')
        elif p.suffix=='.csv':
            if b.lstrip().startswith((b'<',b'{')) or not b.strip():raise IOError('invalid csv '+str(b[:140]))
            h['records']=len(b.splitlines())-1
        elif p.suffix in ('.xml','.vot'):
            from xml.etree import ElementTree as ET
            root=ET.fromstring(b)
            assert root.tag.lower().endswith('votable') or root.tag.lower().endswith('tableset')
        elif p.suffix=='.fits':
            import gzip
            if b.startswith(b'\x1f\x8b'):b=gzip.decompress(b)
            assert b.startswith(b'SIMPLE') and len(b)%2880==0
            h['decompressed_length']=len(b)
        elif p.suffix=='.html':assert b'<html' in b.lower()
        else:raise ValueError(key)
        save(p,b);h.update(end=now(),sha256=file_sha(p))
        save(m,emit(h));print(key,len(b),str(h.get('members',h.get('records','')))[:200],flush=True)
        return b
    except Exception as exc:
        h.update(end=now(),failure=str(exc)[:390]);print(key,'failure',str(exc)[:180],flush=True)
        save(m.with_name(m.name+'.'+str(time.time_ns())+'.failed'),emit(h))
def skypatrol():
    match=get('asassn/match.json',SPACE+'stars/gaia/dr4/'+GID)
    if not match:return
    row=json.loads(match)
    assert str(row['source_id'])==GID
    selected=[x for x in row['matches']if x['sep_mas']<2000.]
    print('Sky Patrol match',str(selected)[:600],flush=True)
    if len(selected)!=1:return
    name=str(selected[0]['star_id']);u=SPACE+'stars/'+name
    for key,suffix,args in [('gaia','/gaia',None),('gaia_phot','/gaia/photometry',None),('lc','/lc',{'format':'json'})]:
        time.sleep(2.6)
        b=get('asassn/'+key+'.json',u+suffix,args)
        if b:
            r=json.loads(b)
            if key=='gaia':print('Summary',str(r['summary'])[:350],'RVs',len((r.get('rv_epochs')or{}).get('columns',{}).get('rv',[])),flush=True)
            else:print(key,len(r['columns'][list(r['columns'])[0]]),flush=True)
def ztf():
    b=get('irsa/ztf.csv','https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',
        {'POS':f'CIRCLE {RA} {DEC} 0.0014','FORMAT':'CSV'})
    if b:print('ZTF',b[:350],flush=True)
def tap(key,base,sql):
    b=get(key,base.rstrip('?'),dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
    if b:print(key,b[:555],flush=True)
    return b
def eso():
    c=f"1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',{RA},{DEC},0.015))"
    q="SELECT TOP 5000 obs_collection,instrument_name,target_name,dataproduct_type,s_ra,s_dec,t_min,t_max,dp_id,access_url FROM ivoa.ObsCore WHERE "+c
    tap('eso/obscore.csv','https://archive.eso.org/tap_obs/sync',q)
    return raw_box()
def catalog():
    q='source_id,radial_velocity,radial_velocity_error,radial_velocity_origin,rv_nb_transits,rv_assumed_sb2,rv_invalid_reason,rv_renormalised_gof,fraction_double_lined,rv_expected_sig_to_noise,rv_single_outlier_probability,has_systemic_rv,phot_variable_best_class'
    tap('esa/rv.csv',END,'SELECT '+q+' FROM gaiadr4.gaia_source WHERE source_id='+GID)
    tap('esa/tables.csv',END,"SELECT table_name FROM TAP_SCHEMA.tables WHERE schema_name='gaiadr4'")
def epochs(names):
    for key in names:
        assert key in {'EPOCH_PHOTOMETRY','EPOCH_PHOTOMETRY_CCD','EPOCH_IMAGE','EPOCH_ASTROMETRY','EPOCH_PARAMETERS_RVS_SINGLE','EPOCH_SPECTRUM_RVS'}
        args=dict(VALID_DATA='false',ID=GID,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT='fits',RETRIEVAL_TYPE=key,USE_ZIP_ALWAYS='true')
        b=get('esa/'+key+'.zip','https://gea.esac.esa.int/data-server/data',args,post=True,timeout=240)
        if not b:continue
def receipts():
    out={}
    for p in sorted(SRC.rglob('*')):
        if not p.is_file()or p.suffix not in ['.meta','.failed']:continue
        v=json.loads(p.read_bytes());assert v['forecast']==file_sha(LOCK)and v['start']>check()['utc']
        out[str(p.relative_to(SRC))]=v
    (ARCH/'receipts.json').write_bytes(emit(out))
def aip():
    host='https://gaia.aip.de/tap/sync'
    for t in ['epoch_astrometry','epoch_photometry','epoch_parameters_rvs_single']:
        b=tap('aip/'+t+'.csv',host,'SELECT TOP 3000 * FROM gaiadr4.'+t+' WHERE source_id='+GID)
        if b is None:break
def esa_get():
    for key in ['EPOCH_ASTROMETRY','EPOCH_PHOTOMETRY','EPOCH_PARAMETERS_RVS_SINGLE']:
        args=dict(VALID_DATA='false',ID=GID,RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT='fits',RETRIEVAL_TYPE=key,USE_ZIP_ALWAYS='true')
        b=get('esa/get_'+key+'.zip','https://gea.esac.esa.int/data-server/data',args,post=False,timeout=310)
        if not b:continue
def catalogues():
    tables=(SRC/'esa/tables.csv').read_text().splitlines()
    names=('vari_planetary_transit vari_eclipsing_binary vari_rotation_modulation vari_flaring_star vari_compact_companion '
           'nss_two_body_orbit nss_multiplicity nss_multiple_orbits nss_non_linear_spectro nss_vim_fl nss_acceleration_astro '
           'rvs_two_body_orbit rv_combined_orbital_solutions all_source_rvs all_source_flags all_source_astrometry '
           'vari_classifier_result vari_summary ap_xp ap_rvs ap_rvs_epoch ap_chem').split()
    for name in names:
        if 'gaiadr4.'+name not in tables:continue
        tap('esa/'+name+'.csv',END,'SELECT TOP 400 * FROM gaiadr4.'+name+' WHERE source_id='+GID)
def raw_box():
    # ESO's spatial conversion raises SQL Server 24201 on malformed rows.
    # Use a larger coordinate box, including corners, with no spatial conversion.
    return tap('eso/raw_box.csv','https://archive.eso.org/tap_obs/sync',
            f'SELECT TOP 5000 dp_id,instrument,ra,dec,target,dp_tech,mjd_obs,prog_id FROM dbo.raw WHERE ra BETWEEN {RA-.025} AND {RA+.025} AND dec BETWEEN {DEC-.025} AND {DEC+.025}')

if __name__=='__main__':
    opt=sys.argv[1]
    check()
    if opt=='direct':
        with ThreadPoolExecutor(3)as p:
            list(p.map(lambda f:f(),[catalog,skypatrol,ztf,eso]))
    elif opt=='epochs':epochs(sys.argv[2:])
    elif opt=='tables':catalogues()
    elif opt=='aip':aip()
    elif opt=='get':esa_get()
    elif opt=='receipts':receipts()
    else:raise ValueError(opt)
