"""Repeat LHS 1903 discovery only, with byte-identical CHEOPS and SPOC inputs."""
import argparse,os,sys,json,hashlib,gzip,io,shutil,tempfile,subprocess,tarfile,csv
from pathlib import Path
from lh_io import sha,read,allowed,P
CODE='da56b3c319b58408830611f4698dc122956dc6568fe7a7b24bd059cbbf08a831'
ROOT=Path(__file__).resolve().parent
OUTPUT=['events.csv','singles.csv','profiles.csv.gz','geometry.csv','linear.csv','steps.csv','known.csv','experiments.csv']
def materialize(r,b,dst):
    import numpy as np
    from astropy.io import fits
    if hashlib.sha256(b).hexdigest()!=r['archive']:raise ValueError('Archive has changed '+r['file'])
    out=io.BytesIO()
    with fits.open(io.BytesIO(b),memmap=False)as hd:
        z=hd[1].data
        if r['kind']=='2min':
            t,f,raw,q=[np.asarray(z[n])for n in ('TIME','PDCSAP_FLUX','SAP_FLUX','QUALITY')]
            good=(q==0)&np.isfinite(t+f)&(f>0)
            np.savez(out,t=t[good].astype('<f8'),f=f[good].astype('<f4'),raw=raw[good].astype('<f4'))
        else:
            names='BJD_TIME MJD_TIME FLUX FLUXERR STATUS EVENT DARK BACKGROUND CONTA_LC SMEARING_LC ROLL_ANGLE LOCATION_X LOCATION_Y CENTROID_X CENTROID_Y'
            np.savez_compressed(out,**{n:np.asarray(z[n]) for n in names.split()})
    data=out.getvalue()
    if hashlib.sha256(data).hexdigest()!=r['extracted']:raise ValueError('Extraction digest '+r['file'])
    p=dst/r['file'];p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data)
def public(rows,dst):
    import requests
    host='https://cheops-webapp-pg.obsuksprd2.unige.ch/'
    s=requests.Session();s.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0','Accept':'application/json'})
    for r in rows:
        if r['kind']=='2min':
            z=s.get(r['url'],timeout=75);z.raise_for_status();materialize(r,z.content,dst)
    for kind in ('default','rinf'):
        names=[q for q in rows if q['kind']==kind]
        for i in range(0,len(names),9):
            group=names[i:i+9]
            wanted={Path(q['product']).name:q for q in group}
            body={'fileType':'lightcurves','filters':{'file_key':{'equal':[q['key']for q in group]}},'aperture':kind}
            try:
                z=s.post(host+'download',data=json.dumps(body),timeout=(15,60));z.raise_for_status()
                token=z.json()['key']
                a=s.get(host+'download/photometry/'+token,params={'compressed':True},headers={'Accept':'application/octet-stream'},timeout=(15,120))
                a.raise_for_status()
            except requests.RequestException:raise RuntimeError('DACE request failed')from None
            with tarfile.open(fileobj=io.BytesIO(a.content),mode='r:*')as tar:
                members=[m for m in tar if m.isfile()]
                if len(members)!=len(group)or set(wanted)!={Path(m.name).name for m in members}:raise ValueError('archive members')
                for m in members:
                    if m.size>50*2**20:raise ValueError('oversized member')
                    materialize(wanted[Path(m.name).name],tar.extractfile(m).read(),dst)
def rows_of(f):
    z=f.read_bytes()
    if f.suffix=='.gz':z=gzip.decompress(z)
    return list(csv.DictReader(io.StringIO(z.decode())))
def check(x,y):
    import numpy as np
    if sha(x)==sha(y):return
    u,v=rows_of(x),rows_of(y)
    if len(u)!=len(v):raise ValueError(x.name)
    for i,(a,b)in enumerate(zip(u,v)):
        if set(a)!=set(b):raise ValueError('columns')
        for k in a:
            if a[k]==b[k]:continue
            try:
                p=np.array(a[k].split(),float);q=np.array(b[k].split(),float)
                if not p.size or p.shape!=q.shape or not np.allclose(p,q,atol=1.e-5,rtol=3.e-6):raise ValueError()
            except ValueError:raise ValueError((x.name,i,k))from None
def run():
    os.chdir(ROOT)
    p=argparse.ArgumentParser()
    p.add_argument('--mode',choices=['local','public','verify'],default='verify')
    p.add_argument('--source',type=Path,default=ROOT.parent)
    a=p.parse_args();files=json.loads(Path('lh_manifest.json').read_bytes())['files']
    for n,d in files.items():
        if not Path(n).resolve().is_relative_to(ROOT)or sha(n)!=d:raise ValueError(n)
    rows=allowed(CODE);print('verified manifest and signed discovery allocation',len(rows),'input hashes',flush=True)
    if a.mode=='verify':return
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.lh-replay-')as folder:
        dst=Path(folder)
        for n in files:
            if Path(n).name in OUTPUT:continue
            f=dst/n;f.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(n,f)
        if a.mode=='public':public(rows,dst)
        else:
            for r in rows:
                src=a.source.resolve()/r['file'];d=dst/r['file']
                if not src.resolve().is_relative_to(a.source.resolve())or sha(src)!=r['extracted']:raise ValueError(r['file'])
                d.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(src,d)
        env=dict(os.environ,TMPDIR=str(dst),MPLCONFIGDIR=str(dst),XDG_CACHE_HOME=str(dst),PYTHONDONTWRITEBYTECODE='1',
                 OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
        for name in ('lh_model.py','lh_edges.py','lh_dynamics.py'):
            subprocess.run([sys.executable,'-B',name],cwd=dst,check=True,env=env)
        for n in OUTPUT:check(P/n,dst/P/n)
        print('verified all',len(OUTPUT),'derived tables')
        print('PASS',a.mode)
if __name__=='__main__':run()
