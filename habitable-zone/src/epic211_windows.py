"""Turn archived Gaia one-dimensional AF samples into registered working sets.

No low-flux, centroid, profile, or on-sky-angle cut is applied at extraction.
Window quality matches ccd211; insist also on full AC height in the main fit.
"""
from epic211_calibration import *
from numpy.lib.format import open_memmap
import math
DT=np.dtype([('sid','<i8'),('tid','<i8'),('det','<i2'),('k','u1'),('full','?'),
             *((k,'f4')for k in ('w','z','dw','shear','psi','pf','bg','bge','dAC')),
             ('image','<f4',(18,))])
def checkfield():
    pre()
    for line in (OUT/'field.sha256').read_text().splitlines():
        h,p=line.split(maxsplit=1)
        assert sha(OUT/p)==h
def frame():
    checkfield()
    return pd.read_csv(OUT/'control_catalog.csv',index_col='source_id',keep_default_na=False,na_values=[''])
def windows(r):
    if r['g_class']!=2 or not r['transit_acq_flags']&32:return
    tid=r['transit_id']
    row=r['ccd_row'];fov=(tid>>15)&3
    assert row==(tid>>12)&7 and fov<=1
    seq=r['ac_win_coord']
    v=np.asarray([k for k in seq[1:]if k is not None and abs(k)<200])
    rate=(v[-1]-v[0])/max(len(v)-1,1)if len(v)>1 else 0.
    for k,arr in enumerate(r['af19_samples']or[],1):
        if arr is None or len(arr)not in (12,18):continue
        if r['ccd_acq_flags'][k]&0xbf or r['ccd_proc_flags'][k]&0x57ef:continue
        if r['gates'][k] or r['n_samp_ac'][k]!=1:continue
        w,z,dw=[r[n][k]for n in ('sample_pos_al','sample_pos_ac','sample_size_al')]
        if w is None or z is None or dw is None or not(abs(w)<10000 and abs(z)<10000 and 30<abs(dw)<90):continue
        if not all((x is not None and math.isfinite(x))for x in arr):continue
        sh=r['shape_af']
        full=bool(sh and all(x==11 for x in sh))
        val=([np.nan]*3+arr+[np.nan]*3) if len(arr)==12 else arr
        # The AL image is in electrons; AC is a single binned sample over 12 pixels.
        w-=3*dw if len(arr)==12 else 0.
        yield (r['source_id'],tid,(fov*7+row-1)*9+k-1,k,full,
          w,z,dw,r['shear_term_ac'][k],r['scan_pos_angle'][k],r['parallax_factor_al'],
          r['background'][k],r['background_err'][k],rate,val)
def chunks(p,sids):
    pf=pq.ParquetFile(p)
    cols=[k for k in pf.schema_arrow.names if k not in ('sm_samples','solution_id')]
    for b in pf.iter_batches(batch_size=1024,columns=cols,use_threads=False):
        i=np.flatnonzero(np.isin(b.column('source_id').to_numpy(),sids))
        if not len(i):continue
        rows=[v for r in b.take(i).to_pylist() for v in windows(r)]
        if rows:yield np.asarray(rows,dtype=DT)
def read_img(role,path=None,ids=None):
    if path is not None:return np.concatenate(list(chunks(path,ids)))
    assert role in ('train','null','target')
    x=frame()
    sel=x[x.case==role]
    dest=ACQ/(role+'.npy')
    if dest.exists():
        y=np.load(dest,mmap_mode='r')
        assert set(np.unique(y['sid']))<=set(sel.index)
        return y
    _,p=load()
    a=np.concatenate(list(chunks(p,sel.index.to_numpy())))
    assert len(a) and set(np.unique(a['sid']))<=set(sel.index)
    if role=='target':
        row=json.loads((CCD/'provenance.json').read_bytes())['sources'][0]
        orig=CCD/row['output_parquet']
        assert sha(orig)==row['output_sha256']
        check=read_img(None,orig,[int(GID)])
        assert a.tobytes()==check.tobytes() and len(a)==429
    np.save(dest,a,allow_pickle=False)
    return a
def offsets(d,gs):
    ix=gs.index.get_indexer(d['sid'])
    assert np.min(ix)>=0
    get=lambda s:gs[s].to_numpy()[ix]
    tau=((d['tid']>>17)*.0002048/86400.-1342.53)/365.25
    psi=np.deg2rad(d['psi'].astype(float))
    wal=get('parallax')*d['pf']+tau*(get('pmra')*np.sin(psi)+get('pmdec')*np.cos(psi))
    zac=tau*(get('pmdec')*np.sin(psi)-get('pmra')*np.cos(psi))
    return (wal-d['w'])/d['dw'],zac-d['z']
def params():
    x=frame()
    h=pq.ParquetFile(next(ACQ.glob('GaiaSource_*.parquet'))).read(columns=['source_id','pmra','pmdec','parallax'],use_threads=False).to_pandas().set_index('source_id')
    return x.join(h[['pmra','pmdec']])
if __name__=='__main__':
    d=read_img(sys.argv[1])
    x=params()
    b,z=offsets(d,x)
    y=d['image']
    print('windows',len(d),'stars',len(np.unique(d['sid'])),'visits',len(np.unique(d['tid'])),flush=True)
    for name,v in [('peak minus position',np.nanargmax(y,axis=1)-b),('peak',np.nanmax(y,axis=1)),('AL',b),('AC approx',z),('dAC',d['dAC']),('BG',d['bg']),('counts',np.nansum(y,axis=1)),('full',d['full'].astype(float))]:
        print(name,np.nanpercentile(v,[0,1,10,50,90,99,100]).round(4),np.isnan(v).sum())
