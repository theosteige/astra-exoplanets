"""Phase-directed positive and inverted controls, with publication-phase uncertainty."""
from sp_scan import *
def ephemeris(z,t):
    epoch=num(z['pl_tranmid'])if z['pl_tranmid']else num(z['pl_orbtper'])
    p=num(z['pl_orbper']);ep=num(z['pl_orbpererr1'])
    return float(max(abs(t-epoch))*ep/p**2)
def group(s,mode):
    rows=catalog(s.star)
    if not rows:return []
    out=[]
    for z in rows:
        p=num(z['pl_orbper']);Kpub=num(z['pl_rvamp']);h=predictor(s.t,z)
        a=build(s,mode,z['pl_name']);r=peak(a,p);v,e,w=signed(a,h);vr,er,wr=signed(a,-h)
        if not np.allclose([v,e,w],[-vr,er,-wr]):raise ValueError('sign check')
        estimate=ephemeris(z,s.t)
        out.append(dict(star=s.star,planet=z['pl_name'],Kpub=Kpub,mode=mode,pipe=s.pipe,nights=len(s.t),jitter=a.jitter,period_phase_drift=estimate,
                    Ksigned=v,esigned=e,Z=w,negative_Z=wr,positive3=int(w>=3.),negative3=int(wr>=3.),**r))
    return out
def controls():
    rows,index=load();out=[];calendar=[]
    for star in PLAN[-2:]:
        for pipe in PIPELINES:
            s,quality=series(rows,index,star,pipe)
            if s is None or len(s.t)<20:continue
            for mode in ('primary','simple','rich','red','rotation','annual'):
                out.extend(group(s,mode))
            if pipe!='primary':continue
            for k,m in [('first',s.t<=np.median(s.t)),('second',s.t>np.median(s.t)),('odd',np.arange(len(s.t))%2==1),('even',np.arange(len(s.t))%2==0)]:
                for x in group(subset(s,m),'primary'):calendar.append(dict(part=k,**x))
    for x in out:
        if x['mode']=='primary'and x['pipe']=='primary':
            print(x['planet'],np.round([x[k]for k in ('P','Kpub','Ksigned','esigned','Z','negative_Z','K','nominal','period_phase_drift')],4))
    if out:write(SP/'controls.csv.gz',out)
    if calendar:write(SP/'control_parts.csv',calendar)
if __name__=='__main__':controls()
