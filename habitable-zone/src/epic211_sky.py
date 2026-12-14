"""Two-dimensional Gaia Sky Mapper data for the pre-existing field split.

The gate and sign checks use primary training stars only. Units are mas,
electrons and Julian years relative to 2017.5. The scan-angle field is
converted to radians only once. Sky Mapper samples are read AC first.
"""
from epic211_windows import *
from epic211_lsf import dates,internal,START
import collections
BASE=OUT/'sky_mapper'
STORAGE=ACQ/'sm'
LOCK='62408c9b907c522e0adbee1f00290535dcf1fa8c84a672738e5e56edc6008d4d'
def check():
    checkfield()
    assert sha(BASE/'plan.md')==LOCK==(BASE/'plan.sha256').read_text().split()[0]
    assert sha(OUT/'control_catalog.csv')=='5928813af204f8ddff418f2c7626d83ea777e2284ed2b1077a16d1336734152c'
def stars(group):
    check()
    g=params()
    if group=='sea':
        a=pd.read_csv(OUT/'seapipe_diagnostic.csv').set_index('source_id')
        assert not len(a.index.intersection(g.index))
        return a
    assert group in ('train','null','target')
    return g[g.case.eq(group)]
ATTR='sample_pos_al sample_pos_ac sample_size_al sample_size_ac shear_term_al shear_term_ac scan_pos_angle background background_err'.split()
NUM='w z dw dz saw saz psi bg bge pal pac'.split()
DTYPE=np.dtype([('sid','<i8'),('tid','<i8'),('det','<i2'),('gate','i2'),('ca','i4'),('cp','i4'),('ta','i4'),
              *((k,'f8') for k in NUM),('image','<f4',(20,3))])
def extract(sids,fi):
    pf=pq.ParquetFile(fi)
    cols=['source_id','transit_id','ccd_row','g_class','sm_samples','n_samp_al','n_samp_ac',
          'transit_acq_flags','gates','ccd_acq_flags','ccd_proc_flags','parallax_factor_al','parallax_factor_ac']+ATTR
    for b in pf.iter_batches(batch_size=4096,columns=cols,use_threads=False):
        ii=np.flatnonzero(np.isin(b.column('source_id').to_numpy(),sids))
        if not len(ii):continue
        x=[]
        for r in b.take(ii).to_pylist():
            if r['g_class']!=2 or not r['sm_samples'] or (r['n_samp_al'][0],r['n_samp_ac'][0])!=(20,3):continue
            im=np.asarray(r['sm_samples'],dtype=float).reshape(20,3)
            tid=r['transit_id'];d=((tid>>15)&3)*7+r['ccd_row']-1
            vals=[r[name][0] for name in ATTR]+[r['parallax_factor_al'],r['parallax_factor_ac']]
            x.append((r['source_id'],tid,d,r['gates'][0],r['ccd_acq_flags'][0],r['ccd_proc_flags'][0],r['transit_acq_flags'],*vals,im))
        if x:yield np.array(x,dtype=DTYPE)
def data(group):
    g=stars(group)
    if group in ('target','null'):
        assert (BASE/'frozen.sha256').exists()
        for line in (BASE/'frozen.sha256').read_text().splitlines():
            h,name=line.split(maxsplit=1)
            assert sha(BASE/name)==h
    STORAGE.mkdir(parents=True,exist_ok=True)
    p=STORAGE/f'{group}.npy'
    if not p.exists():
        _,fi=load()
        x=np.concatenate(list(extract(g.index.to_numpy(),fi)))
        x=x[np.lexsort((x['tid'],x['sid']))]
        np.save(p,x,allow_pickle=False)
    d=np.load(p,allow_pickle=False)
    assert set(np.unique(d['sid']))<=set(g.index)
    return d,g
def coordinates(d,g,psign=1,sgn=1):
    h=g.index.get_indexer(d['sid']);assert h.min()>=0
    at=lambda k:g[k].to_numpy()[h]
    u=(dates(d)-1342.53)/365.25
    psi=np.deg2rad(d['psi'])
    x=u*(at('pmra')*np.sin(psi)+at('pmdec')*np.cos(psi))+at('parallax')*d['pal']
    y=sgn*u*(at('pmdec')*np.sin(psi)-at('pmra')*np.cos(psi))+psign*at('parallax')*d['pac']
    a=x-d['w'];b=y-d['z'];den=d['dw']*d['dz']-d['saw']*d['saz']
    return (a*d['dz']-b*d['saw'])/den,(b*d['dw']-a*d['saz'])/den
def finite(d):
    ok=(dates(d)>START)&np.isfinite(d['image']).all(axis=(1,2))
    for key in NUM:ok&=np.isfinite(d[key])
    return ok&(abs(d['dw']-235.7)<4.)&(abs(d['dz']-707)<10.)
def stats():
    d,g=data('train')
    k=finite(d)
    print('train',len(g),len(d),k.sum())
    for n in ['gate','cp','ca','ta','det']:print(n,collections.Counter(map(int,d[n][k])).most_common(12))
    d=d[k]
    x,y=coordinates(d,g)
    im=d['image'].astype(float)
    m=np.median(im[:,[0,1,2,17,18,19],:],axis=(1,2))
    f=im-m[:,None,None]
    y0=f[:,8:12,:].sum(axis=1)
    x0=f[:,:,1]
    yp=(y0[:,2]-y0[:,0])/y0.sum(axis=1)+1.
    xp=(x0[:,10]-x0[:,9])/(x0[:,9]+x0[:,10])*.5+9.5
    for name,v in [('x',x),('y',y),('xhat',xp),('yhat',yp),('bg',d['bg']),('bge',d['bge']),('m',m),
                   ('counts',f.sum(axis=(1,2))),('max',f.max(axis=(1,2))),('dx',xp-x),('dy',yp-y),('deltaBG',m-16*2.85*d['bg'])]:
        print(name,np.nanpercentile(v,[.1,1,10,50,90,99,99.9]).round(4))
    for ps in [1,-1]:
        for s in [1,-1]:
            a,b=coordinates(d,g,ps,s)
            used=np.isfinite(b)&(abs(yp-1.)<.5)&(abs(b-1.)<.5)
            print('corr',ps,s,np.corrcoef(a[used],xp[used])[0,1],np.corrcoef(b[used],yp[used])[0,1],
                  np.polyfit(b[used]-1.,yp[used]-1.,1))
if __name__=='__main__':stats()
