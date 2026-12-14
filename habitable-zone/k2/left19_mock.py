"""Exercise the three-channel gate and the C12-only two-channel pathway on simulations."""
from types import SimpleNamespace as NS
import json
import numpy as np
from left19_data import restricted,signal,field,scale,RUN,CAD
import left19_search as s
from triplet_fast import phase,shape
from tail19_quality import regular

def case(i):
    config=[(.188,.157,8.15,11.5,35.,1.49,9.56,1.48,2.45,320.,'mid_M'),
            (.121,.10,3.1,4.5,15.5,.86,6.885,.74,1.45,710.,'late_M'),
            (.315,.298,18.,25.,77.,2.29,24.410,2.18,2.21,320.,'mid_M')][i]
    R,M,rv,rg,em,cen,p,d,rp,sig,tier=config
    r=NS(epic=299911914+i,role='discovery',train=(12,),mass=M,r=R,blend=.04,prv=rv,prg=rg,pem=em,
         dur_h=cen,tier=tier,lum=.009,tid=123456789)
    rng=np.random.default_rng(612479+i)
    t=2905.45+np.arange(3800)*CAD
    t=t[(rng.random(len(t))>.08)&~((t>=2953.)&(t<=2958.5))]
    q=np.zeros(len(t),int)
    q[[2,9]]=4194304;q[10]=16777216
    e=2909.678
    ht=shape(phase(t,p,e),d/24.)
    f=rng.normal(0.,sig,len(t))+115.*np.cos(t/1.04)-(rp/(109.076*R))**2*1.e6*ht/(1.+r.blend)
    y=[f+rng.normal(0.,sig*.32,len(t))for k in range(4)]
    y[0][44]=-130000.
    m=np.ones(len(t),bool);m[45]=False
    hits=[]
    for sg in (1,-1):
        a=NS(e=r.epic,c=12,fc=(t,sg*y[0]),ss=(t[m],sg*y[1][m]),pdc=(t,sg*y[2]),sap=(t,sg*y[3]),
             breaks=t[::177],flags=q,inventory=dict(sf=sig),
             j=np.maximum(0,m.cumsum()-1),share_sff=m,k=np.arange(len(t)),share_pdc=np.ones(len(t),bool))
        z,g=restricted(a,r)
        assert z is not None and g['retained']==len(t)-4 and not np.isin(t[[2,9,44,45]],z.fc[0]).any()
        study=s.evaluate(z,r)
        s.activity.evaluate(z,r,study)
        ok=[v for v in study['tested']if v['sign']==sg and (v['screen'] or v.get('diagnostic',False)) and v['track']!='single'and
            s.near(e,p,d/24.,v['epoch'],v['period'])]
        assert ok,(i,sg,[(v['period'],v['track'],v['min_z'],v['max_chi'])for v in study['tested']if v['period']and abs(v['period']/p-1.)<.0035][:8])
        coarse=[v for v in study['tested']if v['sign']==sg and v['track']in ('dense','compact','pair')and
                s.near(e,p,d/24.,v['epoch'],v['period'])]
        initial=max(coarse,key=lambda v:v['score'])
        best=max(ok,key=lambda x:x['score'])
        hits.append(dict(case=i,sign=sg,retained=g['retained'],period=p,epoch=e,true_radius=rp,
                fitted=best['period'],depth=best['depth'],rank_score=best['score'],track=best['track'],screen=best['screen'],
                diagnostic=best.get('diagnostic',False),remaining=best.get('remaining'),coarse=initial['screen'],chi0=initial['max_chi'],chi=best['max_chi'],duration0=initial['duration'],duration=best['duration']))
    for key in ('fitted','depth','rank_score'):
        assert np.isclose(hits[0][key],hits[1][key],rtol=1.e-8)
    return hits

def other():
    r=NS(**json.loads((RUN/'field_control.json').read_bytes()))
    t=2905.45+np.arange(3650)*CAD
    rng=np.random.default_rng(612491)
    t=t[(rng.random(len(t))>.08)&~((t>=2953.)&(t<=2958.5))]
    f=rng.normal(0.,650.,len(t))-2600*shape(phase(t,r.period,r.epoch_bkjd),r.duration)
    ss=f+rng.normal(0.,185.,len(t))
    out=[]
    for sg in (1,-1):
        def simulated(_):
            return r,regular(r,[(12,t,f*sg,650.,t[::150],np.zeros(len(t),int))],[(12,t,ss*sg,680.)])
        d=s.field;s.field=simulated;w=s.defaultdict(list)
        try:s.samefield(False,w)
        finally:s.field=d
        a=[v for v in w['field_rank'] if v['clock']and v['sign']==sg]
        assert a,'Two-channel positive mock failure'
        val=[v for v in w['field_known']if v['sign']==sg]
        assert len(val)==2 and min(v['z']for v in val)>5.
        out.append(dict(case=3,sign=sg,period=r.period,epoch=r.epoch_bkjd,depth=a[0]['depth'],
            retained=w['filtering'][0]['retained'],fitted=a[0]['period'],rank_score=a[0]['rating'],track='field'))
    assert np.isclose(out[0]['rank_score'],out[1]['rank_score'])
    return out

def mock():
    s.activity.symmetric()
    return case(0)+case(1)+case(2)+other()

if __name__=='__main__':
    for hit in mock():print(hit)
