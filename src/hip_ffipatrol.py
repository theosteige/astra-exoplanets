"""Independent processing of the TESS full-frame images via Sky Patrol V3.
The FFI exposures overlap the SPOC and QLP measurements, and are never added
to their likelihood. Sectors 3 and 97 are particularly vulnerable to artifacts.
"""
from hip_groundcheck import *
from hip_auxlikelihood import *
import warnings
HIP=164767175
SECTORS={3:(-71,1800.),30:(-53,600.),97:(-8,200.),107:(0,200.),108:(1,200.)}
def extract():
    f=ffis()
    mask=f['default_quality_mask']
    assert f['time_system']=='BJD_TDB' and f['quality_namespace']=='TESS-Q2' and mask==49335
    x=pd.DataFrame(f['columns']).sort_values('btjd').set_index('image_id')
    assert x.index.is_unique and max(abs(x.bjd-x.btjd-2457000.))<5.e-8
    controls=pd.read_csv(DEST/'ffcontrols.csv')
    stored={}
    for sec,(n,exp) in SECTORS.items():
        p,e,*_=BODIES['outer']
        mid=e+n*p
        el=x[(x.sector==sec)&(abs(x.btjd-mid)<1.3)]
        if sec==3:el=el[el.btjd<1382.535]
        sel=['btjd','flux','flux_err','quality','valid','detected','sector']
        a=el[sel].copy();a['tic']=HIP;a['time']=a.btjd
        stored[sec]=[a]
    for r in controls.itertuples():
        v=get('',f'ctl/{r.tic}_ffis')
        assert str(r.id)==v['source_id'] and v['release_id']==f['release_id']
        ct=pd.DataFrame(v['columns']).set_index('image_id')
        for sec,(n,exp) in SECTORS.items():
            src=stored[sec][0].index
            part=ct[ct.index.isin(src)][sel].copy()
            if part.empty:continue
            part['tic']=r.tic;part['time']=x.loc[part.index,'btjd']
            stored[sec].append(part)
    a=pd.concat([pd.concat(v) for v in stored.values()])
    a.reset_index().to_parquet(DEST/'tess_windows.parquet',index=False)
    return a
def prepare(a,sec,span=.62,allow=False,strict=False):
    p,e,*_=BODIES['outer']
    n,exp=SECTORS[sec];mid=e+n*p
    mask=65535 if strict else (49335 - 16 if allow else 49335)
    a=a[(abs(a.time-mid)<=span)&(a.sector==sec)].sort_values('time')
    a=a[(a.quality&mask==0)&a.valid&a.detected&(a.flux>0)&(a.flux_err>0)].copy()
    idx=a.loc[a.tic==HIP].index
    if not len(idx):return None
    table=a.loc[idx]
    H=table[table.tic==HIP]
    t=H.time.values
    labels=np.array([HIP]+[k for k in a.tic.unique() if k!=HIP])
    dt=t-mid
    g=shape(t,'outer',exp=exp)
    b,c,s=(shape(t,k,exp=exp) for k in ['b','c','s'])
    inc=np.ones(len(t),bool)
    if sec!=3:
        for name,(p1,e1,_,_,d1) in BODIES.items():
            if name!='outer':inc&=abs(phase(t,p1,e1))>1.62*d1/48.
    # Keep only continuous spans connected to in-transit data. Use 6h gap cut.
    if not np.any((g>.005)&inc):return None
    group=np.r_[0,np.cumsum(np.diff(t)>.25)]
    inc&=np.isin(group,group[(g>.005)&inc])
    if np.sum((g<.01)&inc)<4:return None
    A=[];S=[];tics=[]
    for k in labels:
        w=table[table.tic==k].reindex(H.index)
        f=w.flux.values
        err=w.flux_err.values
        ok=np.isfinite(f+err)&inc
        if ok.sum()<.72*inc.sum():continue
        if (ok&(g>.005)).sum()<3:continue
        if (ok&(g<.005)).sum()<3:continue
        zero=np.nanmedian(f[ok])
        r=(f/zero-1.)*1.e6
        if k!=HIP and (robust(r[ok])>1.2e4 or robust(np.diff(r[ok]))>2.e4):continue
        A.append(r);S.append(err/zero*1.e6);tics.append(k)
    if len(tics)<2:return None
    assert tics[0]==HIP
    return t[inc],g[inc],b[inc],np.stack(A)[:,inc],np.stack(S)[:,inc],np.array(tics),H.quality.values[inc]
def rows(a,sec,span=.62,allow=False,strict=False):
    z=prepare(a,sec,span,allow,strict)
    if z is None:return [],[]
    t,g,b,A,S,ids,q=z
    # Control comparison, either native fluxes or removing a common mode.
    result=[];ts=[]
    for j,k in enumerate(ids):
        sel=(ids!=k)&(ids!=HIP)
        if sel.sum()<3:continue
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',category=RuntimeWarning)
            common=np.nanmedian(A[sel],axis=0)
        med=np.nanmedian(common)
        common=np.where(np.isfinite(common),common-med,0.)
        for mode in (['raw','differential','trend'] if k==HIP else ['raw','differential']):
            y=A[j]-(common if mode!='raw' else 0.)
            valid=np.isfinite(y)
            std=robust(np.diff(y))/np.sqrt(2.)
            val=valid&(abs(y-np.nanmedian(y))<max(7*std,5000.))
            if val.sum()<10 or (val&(g>.005)).sum()<3 or (val&(g<.005)).sum()<4:continue
            err=S[j][val]
            err=err*max(1.,std/np.median(err))
            X=basis(t[val],2 if mode=='trend' else 1)
            yy=y[val].copy()
            if sec==3 and k==HIP:yy+=b[val]*620.
            d,r=fixed(t[val],yy,X,err,g[val],out=True)
            zraw='zero' if strict else ('plus_stray' if allow else 'default')
            result.append(dict(sec=sec,tic=k,span=span,filter=zraw,method=mode,
                               n=val.sum(),inside=(val&(g>.005)).sum(),
                               flagged=(q[val]&16!=0).sum(),controls=sel.sum(),**d))
            if k==HIP:
                ts.append(pd.DataFrame(dict(sec=sec,span=span,filter=zraw,method=mode,
                                        time=t[val],g=g[val],b=b[val],q=q[val],resid=r,common=common[val],white=err)))
    return result,ts
def main():
    path=DEST/'tess_windows.parquet'
    if not path.exists() or 'extract' in sys.argv:extract()
    a=pd.read_parquet(path).set_index('image_id')
    controls=[];ts=[]
    for sec in SECTORS:
        for span in ([.62] if sec==3 else [.62,1.2]):
            for allow,strict in [(False,False),(sec==97,sec!=97)]:
                z,y=rows(a,sec,span,allow,strict)
                controls.extend(z);ts.extend(y)
    v=pd.DataFrame(controls)
    pd.concat(ts).to_csv(DEST/'tess_series.csv',index=False)
    v.to_csv(DEST/'tess_control.csv',index=False)
    h=v[v.tic==HIP].copy()
    criteria=['sec','span','filter','method']
    cc=v[v.tic!=HIP].groupby(criteria).delta.agg(['count','max']).reset_index()
    h=h.merge(cc,how='left',on=criteria);h.to_csv(DEST/'tess_target.csv',index=False)
    m=h[(h.span==.62)&(h['filter']!='zero')]
    print(m[['sec','filter','method','n','inside','flagged','delta','depth','lo','hi','count','max']].round(2).to_string(index=False))
if __name__=='__main__':main()

