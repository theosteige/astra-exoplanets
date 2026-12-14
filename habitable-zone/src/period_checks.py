"""Verify discovery scoring against uncompressed time grids and signed controls."""
import numpy as np, pandas as pd,sys, json,io
import period_refine as fine, period_batch as batch, period_grid as pg
import coherent_plan as cp, whiten as wh
from coherent_plan import D,W,ROOT,H,freeze,js
from pathlib import Path
def reference(r,data,candidates):
    parts=pg.prepare(r,data)
    tmin=min(s['t'][0]for s in parts);tmax=max(s['t'][-1]for s in parts)
    checked=0;dif=[]
    for duration,group in candidates.groupby('D'):
        d=round(duration/pg.DT)
        A=wh.matched(parts,d)
        t=np.round(A[:,0]/pg.DT).astype(int)
        scale=np.median(A[:,2])
        assert (np.diff(t)>0).all()
        for h in group.itertuples():
            j=np.arange(np.floor((tmin-h.T)/h.P),np.ceil((tmax-h.T)/h.P)+1)
            times=np.rint((h.T+h.P*j)/pg.DT).astype(int)
            ids=np.searchsorted(t,times).clip(0,len(t)-1)
            index=ids[t[ids]==times]
            q=A[index]
            z=h.sign*q[:,1];u=np.minimum(q[:,2]/scale,1.65)
            assert len(z)==h.n and len(np.unique(q[:,4]))==h.nsec
            a=u@u
            clipped=np.clip(z,-4.8,4.8)*u
            total=clipped.sum()
            loo=np.min((total-clipped)/np.sqrt(a-u*u))
            actual=np.array([total/np.sqrt(a),z@u/np.sqrt(a),loo,(z@u)/a/scale])
            expected=np.array([h.z,h.raw,h.loo,h.depth])
            assert np.allclose(expected,actual,atol=2e-9,rtol=1e-12)
            dif.append(np.max(abs(actual-expected)));checked+=1
    return checked,max(dif)
def verify():
    counts=[];sig=fine.signature()
    for r,_,_,truth in batch.schedules('control'):
        inp=batch.product('control',r.tic)
        v=batch.check(inp,sig['coarse'],r)[1]
        path=fine.output('control',inp)
        _,expected=fine.unpack(path)
        data=cp.read(r)
        n,diff=reference(r,data,expected)
        parts=pg.prepare(r,data)
        rev=[{**s,'G':-s['G']}for s in parts]
        span=max(s['t'][-1]for s in parts)-min(s['t'][0]for s in parts)
        # Reverse the whitened stream and keep its gap pattern and errors.
        test=v.copy();test[:,0]*=-1
        rows=[]
        for d in np.unique(test[:,3]).astype(int):
            rows.extend(fine.refine_width(r,rev,test[test[:,3]==d],d,span))
        frame=pd.DataFrame(rows,columns=fine.KEYS)
        frame.sign*=-1
        result=pd.concat([fine.distinct(frame[frame.sign==s],span)for s in [1,-1]],ignore_index=True)
        np.testing.assert_allclose(expected,result,rtol=2e-12,atol=1e-9)
        counts.append(dict(tic=r.tic,n=n,max_abs=diff,inversion=float(np.max(abs(result.values-expected.values)))))
    return pd.DataFrame(counts)
def evidence():
    x,a=fine.collect('control');u,b=fine.collect('inject')
    assert len(a)==7 and a.full.sum()==7 and (a['rank']==1).sum()==6
    assert len(b)==64 and b.tic.nunique()==32 and (b.groupby('tic').input_sign.sum()==0).all()
    assert not b.duplicated(['tic','input_sign']).any()
    assert (b.groupby('tic')[['radius','period','events']].nunique()==1).all().all()
    stars=pg.stars()
    a['planet']=[batch.recovery.ACTUAL[k][0]for k in a.tic]
    b=b.merge(stars[['tic','rank16','count_early']],validate='m:1')
    b['stratum']=np.where(b.rank16>=1,'high','low')
    result=verify()
    print(result.to_string(index=False))
    tables={'recoveries':a,'injection':b,'arithmetic':result}
    idx={};out=D/'check'
    for key,table in tables.items():
        path=out/(key+'.csv')
        freeze(path,table.to_csv(index=False,float_format='%.13g').encode())
        idx[str(path.relative_to(ROOT))]=H(path)
    index=dict(source=fine.signature(),verifier=H(__file__),tables=idx,
         logic='Recovery requires period within 0.1 percent plus at least 80 percent of observable midpoints within 0.45 injected durations. Any rank in first 80 distinct solutions per sign. Injections share noise within pairs.',
         scope='Existing discovery data only. No new confirmatory test.')
    freeze(out/'index.json',js(index))
    print(H(out/'index.json'))
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    evidence()

