"""Comparison-star data for the four windows. Match spacecraft cadence number."""
from prepare import *
HIP=164767175
IN=Path('data/hip8152')
OUT=R/'hip8152'
MID={3:1382.424109,30:2115.961804,97:3949.886938,107:4275.918073,108:4316.671965}
def list_controls(sec,num=128):
    a=pd.read_parquet(D/'coordinates.parquet',filters=[('sector','=',sec)])
    v=a[a.tic==HIP].iloc[0]
    q=a[(a.tic!=HIP)&(a.camera==v.camera)&(a.ccd==v.ccd)&a.tmag.between(7.2,12.2)].copy()
    q['sep']=np.hypot((q.ra-v.ra)*np.cos(np.radians(v.dec)),q.dec-v.dec)
    q['score']=q.sep+.5*abs(q.tmag-v.tmag)
    s=pd.read_parquet(D/f's{sec:04d}.parquet')
    return q.merge(s[['tic','file']],on='tic').sort_values('score').head(num)
def g(raw):
    tic,sec,file=raw
    p=IN/'controls'/str(sec)/f'{tic}.npz'
    if p.exists():return
    if cache(tic,sec).exists():
        meta=json.load(open(cache(tic,sec).with_suffix('.json')))
        with np.load(cache(tic,sec)) as h:a={k:h[k] for k in h.files}
    else:a,meta=readproduct(raw)
    # Preserve full 5-day region around transit, including flagged times.
    m=abs(a['TIME']-MID[sec])<2.6
    b=io.BytesIO()
    np.savez_compressed(b,**{k:a[k][m] for k in ('TIME','CADENCENO','QUALITY','SAP_FLUX','PDCSAP_FLUX','SAP_BKG','POS_CORR1','POS_CORR2')})
    save(p.with_suffix('.json'),json.dumps(meta,default=str).encode())
    save(p,b.getvalue())
def run():
    for sec in [3,97,107,108,30]:
        q=list_controls(sec);q.to_csv(OUT/f'comparison_{sec}.csv',index=False)
        print(sec,len(q),q.sep.quantile([0.,.5,1.]).to_list(),flush=True)
        jobs=q[['tic','sector','file']].itertuples(index=False,name=None)
        print('missing',parallel(g,jobs,3),flush=True)
if __name__=='__main__':run()
