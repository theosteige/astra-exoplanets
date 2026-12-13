"""Run the same window likelihood on brightening and dimming trial signals.

Screen on the original signed box peaks. Preserve the exact survey data
hashes while streaming original products on demand. Log evidences apply at
selected phases only and must not be interpreted as global odds.
"""
from sparse_vet import *
from lightcurves import readproduct,getobs
from compact import SIDE
from types import SimpleNamespace
import gzip
BASE=R/'visits';BASE.mkdir(exist_ok=True)
def choose(limit=6.8,option='survey'):
    q=pd.read_parquet(R/'main_metrics.parquet')
    m=pd.read_csv(R/'search_cohorts.csv')
    z=q.merge(m[['tic','tmag','rad','mass','batch']],on='tic')
    # Ensure row IDs independent of the order of earlier searches.
    z['key']=[str(t)+'_'+('p'if s>0 else 'n')+str(int(k))for t,s,k in zip(z.tic,z.sign,z['rank'])]
    z['duration']=24.*z.dur
    z['epoch']=z.t0
    z['rid']=z.key
    if option.startswith('batch'):
        ts=pd.read_csv(R/'short_check'/(option[5:]+'.csv')).query('typ=="pdc"')
        keys=[z[(z.tic==r.tic)&(z.sign>0)].iloc[np.argmin(abs(z[(z.tic==r.tic)&(z.sign>0)].period-r.p))]['key'] for r in ts.itertuples() if r.p>3.]
        return z[z.key.isin(keys)]
    if option=='control':
        return z[z.tic.isin([164767175,197591675])&(z.sign>0)&(z['rank']==1)]
    mask=(z.period>3.)&(z.nevt>=3)&(z.nsec2>=2)&(z.chi<4.)&(z.nosec>3.2)&(z.nomax>4.)&(z.z>limit)&(z.local>limit-.2)&(z.dr.between(.4,1.6))&(z.bp<=.6)&(z.red<3.)&(z.opp<10.)&(z.known>.001)
    if option=='pairs':
        mask=(z.period>6.)&(z.nevt==2)&(z.nsec2>=2)&(z.chi<3.)&(z.nosec>4.5)&(z.nomax>4.5)&(z.z>limit)&(z.local>limit-.2)&(z.dr.between(.4,1.6))&(z.bp<=.69)&(z.red<3.)&(z.opp<10.)&(z.known>.001)
    u=z[mask].sort_values('rating',ascending=False)
    return u.groupby(['tic','sign']).head(6)
def input_data(r,rows):
    tic=r.tic;v=signals(tic)
    star=SIDE/f'{tic}.json.gz'
    hdrs=json.loads(gzip.decompress(star.read_bytes()))['source'] if star.exists() else None
    series=[];meta=[]
    for _,sec,name in rows:
        f=cache(tic,sec)
        if f.exists():
            a=json.loads(f.with_suffix('.json').read_bytes())
            assert a['extracted_sha256']==sha(f.read_bytes())
            with np.load(f)as h:x=dict(h)
        else:
            x,a=readproduct((tic,sec,name))
            if f.with_suffix('.json').exists():
                spec=json.loads(f.with_suffix('.json').read_bytes())
                assert a['archive_sha256']==spec['archive_sha256']
        if hdrs is not None:assert hdrs[str(sec)]['archive_sha256']==a['archive_sha256']
        else:assert f.with_suffix('.json').exists(),(tic,sec)
        meta.append((sec,a['archive_sha256']))
        d={k:x[k].astype('d')for k in ['TIME','PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_FLUX','SAP_FLUX_ERR','QUALITY','CADENCENO','SAP_BKG','POS_CORR1','POS_CORR2']}
        t=d['TIME'];ok=np.isfinite(t)&(d['QUALITY']==0)
        block=np.zeros_like(ok)
        for s in v.itertuples():block|=shape_k(t,s,tau(r.rad,r.mass),ratio=1.65)
        series.append((sec,d,ok,block,np.nanmin(t),np.nanmax(t)))
    return series,meta
def assess(r,series,meta):
    path=BASE/(r.key+'.json');rows=[]
    summary=dict(key=r.key,tic=r.tic,period=r.period,epoch=r.epoch,hours=r.duration,sign=r.sign,rad=r.rad,tmag=r.tmag,trial=r.z,
         batch=r.batch,known=r.known,opp=r.opp,local=r.local,sources=meta)
    for tag,k,gap in [('pdc','PDCSAP_FLUX',False),('step','PDCSAP_FLUX',True),('sap','SAP_FLUX',False)]:
        info,a=score(r,k,gap,series=series)
        if info:
            summary.update({tag+'_'+k:float(v)for k,v in info.items()})
            rows.append(a.assign(case=tag))
    if rows:pd.concat(rows,ignore_index=True).to_csv(path.with_suffix('.csv'),index=False)
    save(path,json.dumps(summary).encode())
    return summary
def run(limit,option):
    todo=choose(limit,option)
    done={f.stem for f in BASE.glob('*.json')}
    todo=todo[~todo.key.isin(done)].copy()
    print('new',option,limit,len(todo),todo.tic.nunique(),flush=True)
    rows=getobs(todo.tic)
    by={}
    for row in rows:by.setdefault(row[0],[]).append(row)
    start=time.monotonic();ks=0;bad=[]
    for j,(t,targets)in enumerate(todo.groupby('tic',sort=False)):
        try:
            v,meta=input_data(next(targets.itertuples()),by[t])
            for r in targets.itertuples():
                a=assess(r,v,meta)
                if a.get('pdc_lnz',0.)>10.:
                    print('peak',r.key,round(r.period,6),*[round(a.get(k,-100.),2)for k in ['pdc_lnz','pdc_ln1','step_lnz','sap_lnz']],flush=True)
                ks+=1
        except Exception as e:
            print('failed',t,repr(e)[:130],flush=True)
            import traceback;traceback.print_exc(limit=3)
            bad.append(t)
            if len(bad)>=6:raise
        if j%15==0:print('step',j,ks,round(time.monotonic()-start,2),flush=True)
    print('finished',option,ks,bad,flush=True)
def collect():
    records=[json.loads(f.read_bytes())for f in sorted(BASE.glob('*.json'))]
    z=pd.DataFrame(records).drop(columns='sources')
    z['overall']=np.minimum(z.pdc_lnz,z.step_lnz)+.6*z.pdc_ln1+.2*z.sap_lnz
    z.to_csv(R/'visits.csv',index=False)
    return z
if __name__=='__main__':
    for arg in sys.argv[1:]:
        v,q=arg.split(':');run(float(v),q)
    collect()

