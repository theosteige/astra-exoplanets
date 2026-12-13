"""Raw Keck orders outside the iodine region. Cache 1D differential products.
Cut rows preserve detector positions and quality metrics, not absolute flux.
"""
from hip_raw_extract import *
from hip_hk_stats import hkgeometry
def red(n):return n<=54
def desired(n):return 76<=n<=89 or 46<=n<=54
def saveord(r,overwrite=False):
    file=EX/f"obs{r.name:02d}.npz"
    if file.exists() and not overwrite:return
    with strips(r) as (f,b):
        out={};ds=[]
        for n in list(range(76,90))+list(range(46,55)):
            part=obtain(f,r,b,n)
            if not part:continue
            x,v,e,d,w=part
            ds.append(d)
            out['v'+str(n)]=v.astype('f4')
            out['e'+str(n)]=e.astype('f4')
            out['w'+str(n)]=w
        if not ds:raise ValueError(('no orders',r.name))
        pd.DataFrame(ds).to_csv(file.with_suffix('.csv'),index=False)
        stream=io.BytesIO();np.savez_compressed(stream,**out);save(file,stream.getvalue())
def run():
    g=meta()
    for idx,r in g.iterrows():
        saveord(r)
        if idx%10==0:print('Keck',idx,'through',r.koaid,flush=True)
    f=pd.concat([pd.read_csv(p) for p in sorted(EX.glob('obs*.csv'))],ignore_index=True)
    geo=hkgeometry().iloc[:94].reset_index(drop=True)
    rv=data().query('I==0').reset_index(drop=True)
    assert (geo.file.values==g.koaid.values).all()
    q=f.merge(geo.rename(columns={'file':'koaid'}),on='koaid',how='left')
    assert (q.t.values==rv.t.values[q.obs]).all()
    q['valid']=(q.rms<.30)&(q['corr']>.76)&(q.traceres<.09)&(q.sn>25.)&(q.bad<140)
    q['bervResidual']=q['shift']-q.berv
    # Relative zero in a first-epoch reference, not the stellar systemic velocity.
    b=q[q.valid].groupby('order').bervResidual.median()
    q['bervResidual']-=q.order.map(b)
    q.to_csv(HD/'raw_orders.csv',index=False)
    print(q.groupby('order').agg(n=('obs','size'),ok=('valid','sum'),sn=('sn','median'),cc=('corr','median'),rms=('rms','median'),
              shift=('bervResidual','std'),disp=('bervResidual',fwidth)).round(3).to_string())
if __name__=='__main__':run()
