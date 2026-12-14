"""Sky Mapper companion track responses. The tests share the same orbit IDs."""
from epic211_sky_inject import *
from epic211_motion import xy
from epic211_cool import COOL,POP
def integrity():
    r=pd.read_csv(BASE/'target_full.csv')
    q=pd.read_csv(BASE/'null_full.csv')
    assert len(r)==2 and r.n.min()>=25 and q.sid.nunique()==258
    assert not r.passed.any() and q[q.sign>0].passed15.mean()<.05 and q[q.sign<0].passed15.mean()<.05
    for variant in ('simple','wide'):
        assert not pd.read_csv(BASE/f'target_{variant}.csv').passed15.any()
def batch(label,mode):
    d,x,y,g=get('target')
    integrity()
    S=init(d,g,x,y,mode)
    t=pd.read_parquet(COOL/f'{label}.parquet')
    assert np.array_equal(t.i,np.arange(2**POP[label][2]))
    years=(dates(d)-1342.53)/365.25
    subset=t[(t.maximum>=350.)&(t.minimum<=1900.)]
    results=[];tick=time.time()
    for i in range(0,len(subset),48):
        rows=subset.iloc[i:i+48]
        e,n=xy(rows,years)
        r=np.hypot(e,n)
        pos=np.stack([e,n],axis=2)
        arr=experiment(S,pos,rows.dg.to_numpy(),rows.weak_dg.to_numpy(),241128+i)
        v=dict(i=rows.i.to_numpy(),rmin=r.min(axis=1),rmax=r.max(axis=1),
               **assess(arr),hard18=assess(arr,.70,18.,4.)['hard'],hard12=assess(arr,1.,12.)['hard'])
        for k,val in arr.items():
            for j,m in enumerate(['z','e','l','se','balance','flux','n']):v[k+'_'+m]=val[:,j]
        a=pd.DataFrame(v)
        assert np.isfinite(a).all().all()
        results.append(a)
        if i%2400==0:print(label,mode,i,len(subset),round(time.time()-tick,1),flush=True)
    o=pd.concat(results,ignore_index=True)
    assert np.array_equal(o.i,subset.i)
    save=STORAGE/f'tracks_{label}_{mode}.parquet'
    o.to_parquet(save,compression='zstd',index=False)
    good=o.rmin.ge(350.)&o.rmax.le(1900.)
    j=o.loc[good].copy();j['dm']=t.weak_dg.values[j.i.values]
    b=j.groupby(pd.cut(j.dm,[-.01,2.5,3.,4.,4.5,5.,5.5,6.,6.5,7.,7.5,8.,12.]),observed=True)
    c=b[['plus','minus','broad','broadminus','pair','hard','hard12','hard18']].mean()
    c['n']=b.size()
    c.to_csv(BASE/f'tracks_{label}_{mode}.csv',float_format='%.10g')
    print(label,mode,len(o),int(good.sum()),sha(save),flush=True)
    print(c.round(4).to_string(),flush=True)
if __name__=='__main__':
    for label in sys.argv[1].split(','):
        for mode in sys.argv[2].split(','):batch(label,mode)
