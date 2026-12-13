"""Public spectroscopy with a strict post-training time split."""
from rv_lock import *
from httpdata import save,guard,sha
import gzip,re,io,sys,time,json
DF=Path('data/rv/followup/dace');DF.mkdir(exist_ok=True)
@lru_cache(None)
def public():
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    return SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=Path('ref/anonymous')))
def norm(s):
    return ' '.join(str(s).replace('*','').strip().split())
def get(tic,key,extra=''):
    dst=DF/f'{tic}{extra}.csv.gz'
    if dst.exists():return
    guard()
    x=public().get_timeseries(target=key,rv_sources=None,sorted_by_instrument=False,output_format='pandas')
    if not len(x):
        print('empty',tic,key,flush=True);return
    assert 'rjd' in x and 'rv' in x
    if 'status_public'in x:
        assert not (x.status_public==False).any()
    b=x.to_csv(index=False).encode()
    info=dict(sha256=sha(b),time=time.time(),key=key,spectro='DACE public get_timeseries',n=len(x))
    save(dst.with_suffix('.gz.json'),json.dumps(info,indent=1).encode())
    save(dst,gzip.compress(b,compresslevel=3))
    print('ok',tic,key,len(x),round(x.rjd.max(),3),x.instrument_name.value_counts().head(8).to_dict(),flush=True)
def queue(h):
    p=pd.read_csv(LOCK/'peaks.csv')
    z=h[h.index.isin(p.tic)].copy()
    z['score']=p.groupby('tic').rank_score.max()+np.sqrt(z.newn.clip(0,45))*1.5
    z['name']=z.index.map(p.drop_duplicates('tic').set_index('tic').name)
    z['early']=(z.newn>5)|(z.score>=12.)
    return z.sort_values(['early','score'],ascending=False)
def run(tags):
    t=check();q=queue(t)
    ids=[int(x)for x in tags if x.isdigit()]
    if 'main'in tags:ids+=list(q[q.early].index)
    if 'rest'in tags:ids+=list(q.index)
    if 'more'in tags:ids+=list(q[(q.newn>0)|(q.score>8.)].index)
    if 'list'in tags:print(q[['name','newn','score']].head(12))
    errors=[]
    for i,tic in enumerate(dict.fromkeys(ids)):
        if (DF/f'{tic}.csv.gz').exists():continue
        name=norm(q.loc[tic,'name'])
        st=time.monotonic()
        try:get(tic,name)
        except Exception as e:print('error',tic,name,repr(e)[:130],flush=True);errors.append(tic)
        if len(errors)>5 and len(errors)>.7*(i+1):break
        time.sleep(max(.22,1.1-(time.monotonic()-st)))
    if errors:print('errors',errors)
if __name__=='__main__':run(sys.argv[1:])

