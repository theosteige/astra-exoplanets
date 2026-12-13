"""Archive deterministic nearest TIC comparisons on the QLP detector, Sector 13."""
import csv,hashlib,io,json,subprocess,time,concurrent.futures,datetime,sys
from pathlib import Path
from urllib.parse import urlencode
from astropy.io import fits
import numpy as np
P=Path('release/TOI-2215');D=P/'inputs'
F=Path('data/focused/425561347/peer13')
F.mkdir(parents=True,exist_ok=True)
V='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({
    '-source':'IV/39/tic82','-c':'286.073115744 -32.354282196','-c.rm':65,
    'Tmag':'8.8..11.2','-out':'TIC,RAJ2000,DEJ2000,Tmag,Teff','-out.add':'_r','-out.max':3000})
FIELDS=['SAP_FLUX','KSPSAP_FLUX','KSPSAP_FLUX_SML','KSPSAP_FLUX_LAG']
def sha(buf):return hashlib.sha256(buf).hexdigest()
def get(path,url):
    if path.is_file():return path.read_bytes()
    r=subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','20','--max-time','85',
                      '--proto','=https','--proto-redir','=https',url],stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if r.returncode:raise OSError(str(r.returncode)+' '+r.stderr.decode()[:80])
    b=r.stdout
    if path.suffix=='.fits':assert b.startswith(b'SIMPLE  =') and len(b)<500_000
    tmp=path.with_suffix('.part')
    tmp.write_bytes(b);tmp.replace(path)
    return b
def url(tic):
    z=str(tic).zfill(16)
    return 'https://archive.stsci.edu/hlsps/qlp/s0013/'+'/'.join(z[k:k+4] for k in range(0,16,4))+f'/hlsp_qlp_tess_ffi_s0013-{z}_tess_v01_llc.fits'
def fetch(r):
    row=r.copy();t=int(row['tic']);u=url(t)
    row.update(url=u)
    f=F/f'{t}.fits'
    try:
        data=get(f,u)
        with fits.open(io.BytesIO(data),memmap=False)as h:
            a=h[0].header;z=h[1].data
            assert int(a['TICID'])==t and int(a['SECTOR'])==13
            row.update(sha256=sha(data),camera=int(a['CAMERA']),ccd=int(a['CCD']),samples=len(z),
                    utc=datetime.datetime.fromtimestamp(f.stat().st_mtime,datetime.timezone.utc).isoformat())
            if (row['camera'],row['ccd'])!=(1,3):
                row['state']='other detector'
                return row,None
            cad=z['CADENCENO'].astype(int)
            assert len(cad)==len(np.unique(cad))
            vals=np.stack([z[k].copy().astype(float)for k in FIELDS],axis=1)
            row['state']='delivered'
            return row,(cad,z['TIME'].copy(),z['QUALITY'].copy(),vals)
    except (OSError,KeyError)as ex:
        row['state']='unavailable '+type(ex).__name__
        print(t,row['state'],str(ex)[:93],flush=True)
        return row,None
def go():
    cat=F/'tic.tsv'
    if not cat.exists() and Path('logs/425_neighbor_tic.tsv').is_file():
        cat.write_bytes(Path('logs/425_neighbor_tic.tsv').read_bytes())
    raw=get(cat,V)
    lines=[s for s in raw.decode().splitlines() if s.strip() and not s.startswith('#')]
    rows=[]
    for i,t,ra,dec,mag,temp in csv.reader(lines[3:],delimiter='\t'):
        rows.append(dict(tic=int(t),arcmin=float(i),Tmag=float(mag),ra=float(ra),dec=float(dec)))
    rows.sort(key=lambda x:(x['arcmin'],x['tic']))
    assert rows[0]['tic']==425561347 and len({r['tic']for r in rows})==len(rows)
    choice=[rows[0]]+[r for r in rows if r['arcmin']>8.][:64]
    assert len(choice)==65 and all(8.8<=r['Tmag']<=11.2 for r in choice)
    print('catalog',len(rows),'selected',len(choice),'radius',choice[-1]['arcmin'],flush=True)
    rec=[];data=[];ids=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2)as pool:
        for j,(row,x)in enumerate(pool.map(fetch,choice)):
            rec.append(row)
            if x is not None:
                cad,tm,q,z=x
                if not j:
                    c0=cad;t0=tm
                    assert row['sha256']==json.loads((D/'sources.json').read_text())['13']['archive_sha256']
                _,i1,i2=np.intersect1d(c0,cad,return_indices=True)
                out=np.full((len(c0),len(FIELDS)),np.nan)
                assert np.nanmax(abs(tm[i2]-t0[i1]))<.002
                good=(q[i2]==0)&np.isfinite(tm[i2])
                out[i1[good]]=z[i2[good]]
                data.append(out);ids.append(row['tic'])
            if j%8==0:print('processed',j,'usable incl target',len(ids),flush=True)
    meta=dict(vizier=V,sha256=sha(raw),pool=rows,files=rec,fields=FIELDS)
    (D/'peer13.json').write_text(json.dumps(meta,indent=1)+'\n')
    np.savez_compressed(D/'peer13.npz',cadence=c0,time=t0,tic=np.asarray(ids,dtype=np.int64),flux=np.stack(data))
    print('comparison count',len(ids)-1)
if __name__=='__main__':go()
