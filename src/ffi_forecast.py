"""Predict *unseen sectors* for preliminary box-search signals.

Test a fixed trapezoid with the discovery period, center, and duration,
nominal 0.17 duration ramps and a reference depth estimated from the
native local slope fit. Also inspect a free signed depth, shoulders and
unmatched phases. Photometric extraction, contamination and noise cannot
be assumed equal across sectors. No fit to timing in the fixed test.
"""
from short_check import *
from sparse_follow import qlp
from bs4 import BeautifulSoup
import tess_stars2px as tp
import gzip
from functools import lru_cache
D=R/'extra_sectors';D.mkdir(exist_ok=True)
SV=Path('data/extra_sectors')
@lru_cache(None)
def meta():return pd.read_parquet('data/index/local.parquet').drop_duplicates('tic').set_index('tic')
def lock(tag='initial'):
    f=D/(tag+'_lock.csv')
    if f.exists():raise FileExistsError(f)
    m=meta()
    d=pd.read_csv(SOUT/f'{tag}.csv')
    jobs=[];k=None
    for r in d[(d.typ=='pdc')&(d.raw_dep>0)&(d.raw_ne>=2)&(d.tic!=197591675)].itertuples():
        t=r.tic
        if t in m.index:h=m.loc[t]
        else:
            hd=json.loads(next((CURVE/str(t)).glob('*.json')).read_text())
            h=SimpleNamespace(ra16=hd['RA_OBJ'],dec16=hd['DEC_OBJ'],tmag=hd['TESSMAG'])
        z=tp.tess_stars2px_function_entry(t,h.ra16,h.dec16,scInfo=k);k=z[-1]
        used=sorted(int(a.stem)for a in (CURVE/str(t)).glob('*.npz'))
        for sector in z[3]:
            s=int(sector)
            if s in used or not 0<s<=110:continue
            jobs.append(dict(tic=t,label=str(r.label),sector=s,P=r.p,T=r.epoch,D=r.dur_hr/24.,depth=r.raw_dep,
             src=tag,covs=' '.join(map(str,used)),tmag=h.tmag,ra=h.ra16,dec=h.dec16))
    x=pd.DataFrame(jobs)
    x.to_csv(f,index=False)
    print(len(x),len(x.drop_duplicates(['tic','sector'])))
    sig={str(k):sha(k.read_bytes())for k in [f,SOUT/f'{tag}.csv',Path('src/short_check.py'),Path('src/ffi_forecast.py')]}
    sig['utc']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
    save(f.with_suffix('.json'),json.dumps(sig,indent=1).encode())
    print(x.groupby('tic').sector.nunique().to_dict())
def load(tag):
    f=D/(tag+'_lock.csv')
    for k,v in json.loads(f.with_suffix('.json').read_bytes()).items():
        if k not in ['utc','src/ffi_forecast.py','src/short_check.py']:assert sha(Path(k).read_bytes())==v
    return pd.read_csv(f,dtype={'label':str})
def spoc(tic,sec):
    label=f's{sec:04d}';tid=f'{int(tic):016d}'
    stem='https://archive.stsci.edu/hlsps/tess-spoc/'+label+'/'+('/'.join(tid[i:i+4] for i in range(0,16,4)))+'/'
    dest=SV/str(tic)/f'spoc_{label}.npz'
    if not dest.exists():
        page=document(stem,dest.with_suffix('.html'))
        opts=[s.get('href','')for s in BeautifulSoup(page,'html.parser').select('a')if s.get('href','').endswith(('_llc.fits','_lc.fits'))]
        if not opts:raise ValueError('No LC')
        url=stem+opts[0]
        assert url.startswith(stem)and '..'not in opts[0]
        r=ses().get(url,timeout=(10,90));r.raise_for_status();b=r.content
        assert b.startswith(b'SIMPLE')and len(b)%2880==0
        with fits.open(io.BytesIO(b),memmap=False)as h:
            assert int(h[0].header['TICID'])==tic and int(h[0].header['SECTOR'])==sec
            assert h[1].header['TIMESYS']=='TDB'and h[1].header['BJDREFI']==2457000.
            assert all(fitscheck(z,b)for z in h if 'CHECKSUM'in z.header)
            a=h[1].data
            y={k:a[k].astype('d')for k in FIELDS if k in a.names}
            meta={k:h[1].header.get(k)for k in ['CROWDSAP','TIMEDEL','FLFRCSAP','TSTART','TSTOP']}
        buf=io.BytesIO();np.savez_compressed(buf,**y)
        save(dest.with_suffix('.json'),json.dumps(dict(url=url,sha256=sha(b),extracted_sha=sha(buf.getvalue()),meta=meta),indent=1).encode())
        save(dest,buf.getvalue())
    with np.load(dest)as g:return dict(g)
def load_sec(t,s,kind):
    if kind=='spoc':return spoc(t,s)
    if kind=='qlp':return qlp(t,s)
    raise ValueError(kind)
def fetch(tag,kind):
    x=load(tag).drop_duplicates(['tic','sector'])
    x=x.sort_values(['tmag','tic','sector'])
    def getq(j):
        a=x.loc[j];t=int(a.tic);s=int(a.sector)
        try:
            h=load_sec(t,s,kind)
            print('ok',kind,t,s,len(h['TIME']),round(np.nanmin(h['TIME']),4),round(np.nanmax(h['TIME']),4),flush=True)
        except Exception as e:print('absent',kind,t,s,str(e)[:85],flush=True)
    print(parallel(getq,x.index.tolist(),2))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        tag,k=arg.split(':')
        if k=='freeze':lock(tag)
        else:fetch(tag,k)

