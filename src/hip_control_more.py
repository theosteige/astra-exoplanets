"""Further controls at matched detector times. Includes 20 s data near the target
and every 6–13.5 mag two-minute star observed in all four sectors within 9 deg.
"""
from hip_check_controls import *
from hip_other import P
from hip_fastpixels import fetch_windows
from lightcurves import links
from hip_localize import shape
CT=IN/'controls_more'
CT.mkdir(exist_ok=True)
COUT=OUT/'controls_more'
COUT.mkdir(exist_ok=True)
SEC4=[30,97,107,108]
def spatial():
    a=pd.read_parquet(D/'coordinates.parquet',filters=[('sector','in',SEC4)])
    a['sep']=np.hypot((a.ra-26.209)*.949,a.dec+18.4015)
    a=a[a.sep<20].copy()
    d0=a[a.tic==HIP].set_index('sector')
    a['match']=(a.camera==a.sector.map(d0.camera))&(a.ccd==a.sector.map(d0.ccd))
    return a
def sample():
    a=spatial()
    o=a[(a.sep<9)&a.tmag.between(6.,13.5)]
    q=o.groupby('tic').agg(N=('sector','nunique'),n=('match','sum'),sep=('sep','max'),tmag=('tmag','median'))
    idx=q[(q.N==4)&(q.index!=HIP)].index
    s=o[o.tic.isin(idx)].sort_values(['sector','tic'])
    assert len(s)==len(idx)*4
    shots=[]
    for sec in SEC4:
        f=pd.read_parquet(D/f's{sec:04d}.parquet')[['tic','file']]
        h=s[s.sector==sec].merge(f,on='tic')
        shots.append(h)
    return pd.concat(shots,ignore_index=True)
def fast_targets():
    a=spatial();z=[]
    for sec in [97,107,108]:
        text=(P/f'tesscurl_sector_{sec}_fast-lc.sh.txt').read_text()
        u=[s.split()[-1].split('/')[-1] for s in text.splitlines() if '_fast-lc' in s]
        tab=pd.DataFrame(dict(tic=[int(p.split('-')[2]) for p in u],file=u))
        s=a[(a.sector==sec)&(a.match)&a.tmag.between(6.5,12.5)&(a.tic!=HIP)].merge(tab,on='tic')
        z.append(s)
    return pd.concat(z,ignore_index=True)
def cpath(tic,sec):
    return CT/str(sec)/(str(tic)+'.npz')
@lru_cache(None)
def fast_lc(sec):
    with np.load(P/f's{sec:04d}_fast.npz') as z:return {k:z[k] for k in z.files}
def part(row):
    tic,sec,name=row
    fn=cpath(tic,sec)
    if fn.exists():return
    u=links(tic,sec,name)[0]
    src=fast_lc(sec)
    time0=src['TIME']
    rows=np.flatnonzero(abs(time0-MID[sec])<1.3)
    i,j=int(rows[0]),int(rows[-1]+1)
    def fetch(b,e):
        h={'Range':f'bytes={b}-{e-1}'}
        with ses().get(u,headers=h,timeout=(12,70),stream=True) as r:
            r.raise_for_status()
            assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {b}-{e-1}/')
            buf=r.content
            assert len(buf)==e-b
            return buf,r.headers.get('ETag')
    hb,etag=fetch(0,25920);d=io.BytesIO(hb)
    H=fits.Header.fromfile(d);h=fits.Header.fromfile(d)
    assert h['BJDREFI']==2457000 and H['TICID']==tic and H['SECTOR']==sec and h['NAXIS2']==len(time0)
    loc=d.tell();nr=h['NAXIS1'];beg=loc+i*nr;end=loc+j*nr
    b,et=fetch(beg,end);assert etag==et
    h['NAXIS2']=j-i
    for k in ['DATASUM','CHECKSUM']:
        if k in h:del h[k]
    tab=fits.BinTableHDU.fromstring(h.tostring().encode()+b+b'\0'*((-len(b))%2880)).data
    assert np.array_equal(tab['CADENCENO'],src['CADENCENO'][i:j])
    assert np.nanmax(abs(tab['TIME']-time0[i:j]))<.003
    a={k:np.array(tab[k]) for k in ['TIME','CADENCENO','QUALITY','SAP_FLUX','PDCSAP_FLUX','SAP_BKG','POS_CORR1','POS_CORR2']}
    x=io.BytesIO();np.savez_compressed(x,**a)
    info=dict(tic=tic,sec=sec,url=u,start=beg,end=end,first=i,last_excl=j,etag=et,sha256=sha(b),header_sha256=sha(hb),extracted=sha(x.getvalue()),time=time.time())
    save(fn.with_suffix('.json'),json.dumps(info,indent=1).encode())
    save(fn,x.getvalue())
def retrieve():
    for test,func,fetch in [('fast',fast_targets,part),('all4',sample,g)]:
        v=func();v.to_csv(COUT/f'{test}.csv',index=False)
        print('stars',test,len(v),v.tic.nunique(),flush=True)
        jobs=list(v[['tic','sector','file']].itertuples(index=False,name=None))
        failed=[]
        for j in range(0,len(jobs),32):
            guard();failed+=parallel(fetch,jobs[j:j+32],2)
            print(test,j,'of',len(jobs),'failed',len(failed),flush=True)
            if len(failed)>6:break
if __name__=='__main__':retrieve()

