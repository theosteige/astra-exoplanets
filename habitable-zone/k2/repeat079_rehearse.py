"""Simulated star and invented decisions exercise the comparison pipeline without file access."""
import sys
sys.path.insert(0,'design/interlock/imports')
import io,json
from types import SimpleNamespace as NS
import numpy as np,pandas as pd
from repeat079_model import align,process,inject,predict,fixed,phase,trapezoid
from repeat079_synthetic import simulate
from repeat079_calibrate import decision,serial,EXCLUDE,catalog,checkrow,R,D,metadata
def exercise(full=True):
    n=0
    for e in (*catalog(),*EXCLUDE,0):
        v=catalog().get(e);role=v.role if v else 'strict'
        for c in range(1,20):
            if v and c==18:
                checkrow(e,c,role)
                continue
            try:checkrow(e,c,role)
            except ValueError:n+=1
            else:raise AssertionError((e,c,role))
    assert n==742 and len(metadata())==111
    rows=pd.read_csv(R/'experiments.csv')
    planets=pd.read_csv(D/'fill_track/known.csv')
    assert len(rows)==420 and len(planets)==3 and set(planets.pl_name)=={'K2-124 b','K2-343 b','K2-343 c'}
    inj=rows.merge(pd.read_csv(R/'passages.csv')[['epic','role','matched']],on='epic')
    inj['qualify']=inj.kind.eq('core');inj['success']=inj.qualify
    null=inj[inj.rep.eq(0)&inj.kind.eq('core')].copy()
    null['qualify']=False;null['p_coverage']=1.
    known=pd.concat([planets.assign(sign=s,success=(s==1))for s in (1,-1)])
    def test(expected,why):
        r,_=decision(known,null,inj,list(range(37)),[])
        assert r['passed']==expected and r['target_release']is False,why
    test(True,'known-and-null')
    null.loc[null.index[0],'qualify']=True;test(False,'one null')
    null['qualify']=False
    inj.loc[inj.role.eq('strict')&inj.sign.eq(-1),'success']=False;test(False,'one sign one stratum')
    inj['success']=inj.qualify
    inj.loc[inj.kind.eq('impulse'),'qualify']=True;test(False,'impulses')
    inj['qualify']=inj.kind.eq('core')
    known.loc[known.pl_name.eq('K2-124 b'),'success']=False;test(False,'positive control missed')
    print('Guard rejects',n,'signed decision fixtures passed')
    if not full:return
    a=simulate(12345,999);z=np.zeros(len(a.t),int)
    b=('BJD - 2454833, Corrected Flux\n'+''.join('%.10f,%.10f,\n'%(t,1.+y*1.e-6)for t,y in zip(a.t,a.s))).encode()
    raw=align(-999,a.t,1.+a.f*1.e-6,z,b,a.t,z)
    assert np.array_equal(raw.t,a.t)
    q=process(raw);res=list(predict(q,aliases=True))
    assert len(res)==2 and all(k in res[0]for k in ['ln_div2','ln_div3','ln_2P0','ln_2P1'])
    v,=rows.iloc[:1].itertuples()
    x,=predict(process(inject(raw,v)),signs=[v.sign])
    f=planets.iloc[-1]
    trial=process(inject(raw,NS(period=f.pl_orbper,epoch=f.pl_tranmid-2454833.,duration=f.pl_trandur/24.,kind='core',depth=3800.,sign=1)))
    pos,anti=fixed(trial,f.pl_orbper,f.pl_tranmid-2454833.,f.pl_trandur/24.)
    assert pos['success']and not anti['success']
    assert json.loads(serial([pos,anti,x,res]))[0]['success']
    return dict(rejections=n,blank=res,injected=x,positive=[pos,anti])
if __name__=='__main__':print(json.dumps(exercise(),default=str)[:130])
