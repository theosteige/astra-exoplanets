"""Only public archival data for the new group of TOI stars."""
from multi_ext_lock import *
import field_archives as fa
from additional_surveys import base
import hip_skypatrol as sp
from pathlib import Path
from urllib.parse import quote
import gzip,traceback
X=Path('data/focused')
NAMES={A:'TOI-2810',B:'TOI-4297',G:'TOI-1892',J:'TOI-1449'}
def safe(call):
    try:call()
    except Exception as err:print('failed',repr(err)[:190],flush=True)
def exofopfile(r):
    assert r.url=='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+str(r.fid)
    assert Path(r.fname).name==r.fname
    n=X/str(r.tic)/'fop'/r.fname
    a=document(r.url,n,lambda b:len(b)>64 and not (b'html'in b[:32].lower()or b'<head'in b[:200].lower()))
    print(r.tic,r.fid,len(a),r.fname,flush=True)
def highres():
    x=pd.read_csv(R/'submitted_files.csv')
    fids=[233549,233713,233059,232541,232534,230690,229371,244165,1101484,954802,954304,894207,894208,67954,225074,89328,954510]
    z=x[x.fid.isin(fids)]
    print(parallel(exofopfile,z.itertuples(index=False),2))
def sky(t):
    sp.LOC=X/str(t)/'sky';sp.LOC.mkdir(exist_ok=True)
    g=int(pd.read_csv(OUTFIELD(t)).id.iat[0]);sp.SOURCE=str(g)
    x=sp.get('stars/gaia/dr4/'+str(g),'matching')
    print(t,'matches',len(x['matches']),flush=True)
    assert str(x['source_id'])==str(g)
    for m in x['matches'][:2]:
        root='stars/'+str(m['star_id'])
        for v,post in [('gaia','/gaia'),('epoch','/gaia/photometry'),('lc','/lc'),('star','')]:
            tag=str(m['star_id'])+'_'+v
            if not (sp.LOC/(tag+'.json')).exists():time.sleep(2.7)
            d=sp.get(root+post,tag,**({'format':'json'}if v=='lc'else{}))
            if v in ('epoch','gaia'):assert str(d['source_id'])==str(g)
        print(t,root,flush=True)
def OUTFIELD(t):return R/'focused'/f'{t}_neighbors.csv'
def wasp(t):
    h=pd.read_csv(base/f'{t}_superwasptimeseries.csv.gz')
    if not len(h):return
    r=pd.read_csv(OUTFIELD(t)).iloc[0]
    i=np.argmin(np.hypot((r.ra-h.ra)*np.cos(np.deg2rad(h.dec)),r.dec-h.dec))
    a=h.iloc[i]
    url='https://exoplanetarchive.ipac.caltech.edu/data/ETSS/SuperWASP/FITS/DR1/'+a.tile+'/'+a.sourceid+'.fits'
    b=document(url,X/str(t)/'wasp.fits',lambda b:b[:6]==b'SIMPLE')
    with fits.open(io.BytesIO(b))as d:
        assert len(d[1].data)==a.npts
        print(t,'WASP',a.sourceid,a.npts,d[1].data.names[:10],flush=True)
def spectra(t):
    fa.FIELDS[t]=(None,None)
    a,d=fa.field(t)
    query=f"""SELECT TOP 1500 instrument_name,target_name,t_min,dataproduct_type,obs_id,obs_collection,obs_release_date,calib_level,access_url
      FROM ivoa.ObsCore WHERE 1=INTERSECTS(s_region,CIRCLE('ICRS',{a},{d},.008))"""
    u=fa.query('eso',query,f'multi_{t}',True)
    print(t,'ESO',u.instrument_name.value_counts().to_dict(),flush=True)
def dace(t):
    import rv_dace as rd
    rd.DF=X/str(t)
    ids=[NAMES[t],NAMES[t].replace('-',''),f'TIC {t}']
    for s in ids:
        try:rd.get(t,s,extra='_dace')
        except Exception as err:print('rv error',s,repr(err)[:85],flush=True)
        if (rd.DF/f'{t}_dace.csv.gz').exists():break
    from hip_cheops import public
    p=rd.DF/'cheops.csv.gz'
    if p.exists():return
    for s in ids:
        try:
            q=public().get_lightcurve(target=s,aperture='default',output_format='pandas')
            if len(q)>3:
                v=q.to_csv(index=False).encode()
                save(p,gzip.compress(v));save(p.with_suffix('.gz.json'),json.dumps(dict(time=time.time(),target=s,n=len(q),sha256=sha(v),product='DACE public get_lightcurve')).encode())
                print(t,'CHEOPS',s,len(q));break
        except Exception as err:print('CHEOPS',s,repr(err)[:108],flush=True)
def fast():
    m={}
    for t in NAMES:
        for s in star(t).secs:
            if s>=27:m.setdefault(s,[]).append(t)
    for s,ts in m.items():
        name=f'tesscurl_sector_{s}_fast-lc.sh'
        u='https://archive.stsci.edu/missions/tess/download_scripts/sector/'+name
        try:
            a=document(u,X/'fast'/(name+'.gz'),lambda b:b'curl'in b,gz=True)
            for t in ts:
                rows=[v for v in a.decode().splitlines() if f'-{t:016}-'in v]
                if len(rows)!=1:print(t,s,'none',len(rows),flush=True);continue
                fn=rows[0].split()[-1].split('/')[-1];assert fn.endswith('fast-lc.fits')and fn.startswith('tess')
                f=X/str(t)/f'fast_{s}.npz'
                if not f.exists():
                    a1,meta=readproduct((t,s,fn))
                    z=star(t)
                    keep=abs(delta(a1['TIME'],z.p,z.e))<max(1.,5.*z.d)
                    buf=io.BytesIO();np.savez_compressed(buf,**{k:v[keep]for k,v in a1.items()});meta['subset_sha256']=sha(buf.getvalue())
                    save(f,buf.getvalue());save(f.with_suffix('.json'),json.dumps(meta,indent=1).encode())
                print(t,s,'fast',f.stat().st_size,flush=True)
        except Exception as err:print('failed',s,repr(err)[:168],flush=True)
if __name__=='__main__':
    check()
    for tag in sys.argv[1:]:
        if tag=='highres':highres()
        elif tag=='fast':fast()
        else:
            for t in [B,A,J,G]:safe(lambda:globals()[tag](t))

