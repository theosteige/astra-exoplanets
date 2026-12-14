"""Acquire and split local matched Gaia GDR4 G<16 image calibrators.

Uses only sources in the same published Golden Sample file as the target.
No image measurements enter the selection. The public images (large parent
file) can be reconstructed exactly using the checksums recorded by ccd211.
"""
from epic211_al import *
from scipy.spatial import cKDTree
import shutil
ACQ=WORK/'field'
CCD=TOP/'ccd211'
ASTRO=TOP/'astrom211'
def read_paths():
    pre()
    c=json.loads((CCD/'provenance.json').read_bytes())
    assert c['registration_sha256']==sha(OUT/'registration.md')
    row=c['sources'][0]
    assert str(row['source_id'])==GID
    a=json.loads((ASTRO/'provenance.json').read_bytes())
    gs=a['upstream_files'][0]
    assert gs['product']=='GaiaSource'
    return [(x,y,z)for x,y,z in [(gs['url'],gs['size_bytes'],gs['upstream_md5']),
        (row['cdn_url'],row['cdn_file_size'],row['cdn_official_md5'])]]
def read_file(url,n,md5):
    assert url.startswith('https://cdn.gea.esac.esa.int/Gaia/gdr4/')
    ACQ.mkdir(parents=True,exist_ok=True)
    f=ACQ/url.split('/')[-1]
    if not f.exists():
        assert shutil.disk_usage(ACQ).free > 13.5*2**30+n
        partial=f.with_suffix('.part')
        t=now()
        with requests.get(url,timeout=(12,180),stream=True)as r:
            r.raise_for_status()
            with partial.open('wb')as w:
                for piece in r.iter_content(1<<20):w.write(piece)
        assert partial.stat().st_size==n
        with partial.open('rb')as fp:assert hashlib.file_digest(fp,'md5').hexdigest()==md5
        partial.rename(f)
        put(f.with_suffix('.json'),emit(dict(url=url,bytes=n,upstream_md5=md5,start=t,stop=now(),sha256=sha(f))))
    with f.open('rb')as fp:assert hashlib.file_digest(fp,'md5').hexdigest()==md5
    print(f.name,n,sha(f),flush=True)
    return f
def load():
    return [read_file(*arg)for arg in read_paths()]
def select(fg,fi):
    cols='source_id ra dec phot_g_mean_mag bp_rp nu_eff_used_in_astrometry pseudocolour parallax ruwe ipd_frac_multi_peak ipd_frac_odd_win ipd_frac_high_gof ipd_gof_harmonic_amplitude astrometric_excess_noise astrometric_params blended'.split()
    gs=pq.ParquetFile(fg).read(columns=cols,use_threads=False).to_pandas()
    ids=pq.ParquetFile(fi).read(columns=['source_id'],use_threads=False).column(0).to_numpy()
    ind,counts=np.unique(ids,return_counts=True)
    t=gs.set_index('source_id')
    ij=t.index.intersection(ind);a=t.loc[ij].copy()
    a['nvis']=pd.Series(counts,index=ind)
    assert int(GID) in a.index
    d=np.deg2rad(t.dec);r=np.deg2rad(t.ra)
    xyz=np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
    sep=cKDTree(xyz).query(xyz,k=2)[0][:,1]*206264.806
    a['nearest']=pd.Series(sep,index=t.index).loc[a.index]
    a['dist']=np.hypot(np.cos(np.deg2rad(DEC))*(a.ra-RA),a.dec-DEC)
    keep=(a.dist>.02)&(a.phot_g_mean_mag.between(13.4,15.97))&(a.bp_rp.between(.65,3.7))&(a.nvis>=28)&a.ipd_frac_multi_peak.eq(0)&a.ipd_frac_odd_win.lt(4)&a.ruwe.between(.8,1.17)&a.astrometric_excess_noise.lt(.18)&(a.nearest>4)
    a['reserve']=a.index.map(lambda k:int(hashlib.sha256(('comparison_211_'+str(k)).encode()).hexdigest()[:6],16)%5==0)
    a['case']=np.where(keep,np.where(a.reserve,'null','train'),'other')
    a.loc[int(GID),'case']='target'
    t=a[a.case!='other'].copy()
    print('File, rows, local, eligible, Groups',len(ind),len(ids),len(ij),len(t),t.groupby('case').size().to_dict())
    print(t.groupby(['case',pd.cut(t.bp_rp,[.65,1.4,1.9,2.12,2.65,3.7])],observed=True).size())
    put(OUT/'control_catalog.csv',t.to_csv(float_format='%.10g').encode())
    return t
if __name__=='__main__':
    a=load();select(*a)
