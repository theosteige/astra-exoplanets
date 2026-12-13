"""Period diagnostics from all trial frequencies rather than the top-65 output."""
from hip_resample import *
from bls import grid,kernel
from pathlib import Path
DEST=OUT/'figdata'
def scans():
    for label,planet in [('full',True),('subtracted',False)]:
        t,y,w,sec,tau1=pprep(products(no_planet=not planet))
        t=np.ascontiguousarray(t,dtype='f8')
        x=np.ascontiguousarray(t-t.min(),dtype='f8')
        w=np.ascontiguousarray(w,dtype='f4')
        wy=np.ascontiguousarray(-y*w,dtype='f4')
        freq,m,ds=grid(tau1,x.max(),.47,42.)
        assert len(freq)==381134
        out=np.zeros((len(freq),2,6),'f8')
        z=kernel()(x.ctypes.data,w.ctypes.data,wy.ctypes.data,len(t),freq.ctypes.data,m.ctypes.data,ds.ctypes.data,len(freq),4,w.sum(dtype='f8'),wy.sum(dtype='f8'),1,out.ctypes.data)
        assert z==0
        p=1./freq
        d=np.sqrt(out[:,0,0]);u=np.sqrt(out[:,1,0])
        print(label,len(p),p[np.argmax(d)],d.max(),p[np.argmax(u)],u.max(),flush=True)
        if planet:assert abs(d.max()-11.83869089)<.002
        else:assert abs(p[np.argmax(d)]-5.83932)<.001
        v=pd.DataFrame(dict(period=p,dip=d,invert=u))
        v.to_parquet(DEST/('periodogram_'+label+'.parquet'))
    thin()
def thin():
    vals=[]
    for key in ['full','subtracted']:
        a=pd.read_parquet(DEST/f'periodogram_{key}.parquet')
        group=(np.log(a.period/.47)/np.log(42./.47)*900).astype(int)
        for col in ['dip','invert']:
            g=a.groupby(group)[col]
            v=a.loc[g.idxmax(),['period',col]].rename(columns={col:'score'})
            v['name']=key
            v['series']=col
            vals.append(v)
    q=pd.concat(vals,ignore_index=True);q.to_csv(DEST/'periodogram.csv',index=False)
    s=pd.read_parquet(DEST/'periodogram_full.parquet').query("40.61 < period < 40.91")
    s.to_csv(DEST/'closeup.csv',index=False)
    a=pd.read_parquet(DEST/'periodogram_full.parquet')
    print('peaks')
    for lo,hi in [(.47,4),(4,5.82),(5.82,5.85),(5.85,10),(10,18),(18,35),(35,42)]:
        w=a.loc[a.period.between(lo,hi)]
        v=w.loc[w.dip.idxmax()]
        print(f'{lo}-{hi}: {v.period:.7f} d {v.dip:.3f}')
if __name__=='__main__':scans()

