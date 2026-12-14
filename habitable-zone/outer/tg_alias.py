"""Exploratory competitor diagnostics from S43 + S71 only."""
from mt_shape import get_banks,sample,combine,readcsv,MT
from pathlib import Path
import numpy as np,csv,json,math,gzip,hashlib
Q=Path('teeg');T='257870150'
def emit(p,r):
    with (Q/p).open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def run():
    banks=get_banks(T);assert set(banks)=={43,71}
    forecast=next(r for r in readcsv(MT/'forecast.csv')if r['which']=='MS00890')
    t,p,h=[float(forecast[k])for k in ('epoch_bjd','period','hour')]
    events=t+np.array([-30,-29,29,30])*p
    star=next(r for r in readcsv(MT/'stars.csv')if r['tic']==T)
    pin,pout=map(float,(star['pin'],star['pout']))
    def evaluate(t0,p0,ratio=1.):
        r=dict(epoch=t0,period=p0,hour=h/.87*ratio,sign=1)
        xs=sample(banks,r)
        if len(xs)<2:return None,[]
        m=[combine(xs,k)for k in ('a','p','s')]
        hit=np.abs((events-t0+.5*p0)%p0-.5*p0)*24.
        return dict(epoch=t0,period=p0,width=h*ratio,n=len(xs),common=int(sum(hit<=h/2)),max_offset_hr=float(max(hit)),pdc_depth=m[1]['depth'],pdc_z=m[1]['z'],sap_z=m[2]['z'],minimum_z=min(q['z'] for q in m),loo=min(q['loo']for q in m),chi=max(q['chi']for q in m)),xs
    direct,x=evaluate(t,p)
    assert len(x)==4 and direct['common']==4
    emit('events.csv',x)
    ctest=[];df=events[-1]-events[0]
    for n in range(math.ceil(df/(pout*1.3)),math.floor(df/2.5)+1):
        row,_=evaluate(float(events[0]),df/n)
        if row:ctest.append(dict(cycles=n,hz=int(pin<=row['period']<=pout),**row))
    ctest.sort(key=lambda r:-r['minimum_z'])
    emit('cycles.csv',ctest)
    known=next(x for x in json.load(gzip.open(MT/'public.json.gz'))if str(x['tic'])==T)
    prior=[]
    for q in known['planet_parameters']:
        a,e=float(q['per']),float(q['per_e'])
        for m in range(1,7):
            for n in range(1,7):
                b=a*m/n
                if math.gcd(m,n)>1 or not 2.5<=b<=30.:continue
                # Circular arc enclosing all four events. The minimum maximum
                # timing residual is half its width for a free-phase ephemeris.
                v=np.sort((events-t)%b);arc=b-max(np.diff(np.r_[v,v[0]+b]))
                ratios=[(min(v0, b-v0))for v0 in v]
                prior.append(dict(label=q['name'],catalog_period=a,catalog_sigma=e,m=m,n=n,trial=b,relative=abs(b/p-1.),minimax_resid_hr=arc*12.,sigma_sep=abs(p-b)/math.sqrt((e*m/n)**2+float(forecast['v11']))))
    prior.sort(key=lambda r:r['relative']);emit('harmonics.csv',prior)
    candidates=[r for r in readcsv(MT/'alias.csv.gz')if r['tic']==T and r['sign']=='1']
    emit('all_dimming.csv',candidates)
    simple=[]
    for n in [1,2,3,4,5]:
        r,visits=evaluate(t,p/n)
        off=[v for v in visits if v['cycle']%n]
        z=combine(off,'p')['z']if len(off)>1 else None
        simple.append(dict(submultiple=n,covered_between=len(off),additional_z=z,**r))
    emit('submultiples.csv',simple)
    print('best cycle',[(r['cycles'],round(r['period'],5),round(r['minimum_z'],3),r['common'])for r in ctest[:6]])
    print('covered',[(r['submultiple'],r['covered_between'],r['additional_z'])for r in simple])
    print('full agreement HZ',[(r['cycles'],round(r['minimum_z'],2))for r in ctest if r['hz']and r['common']==4])
    print('harmonic minimum offset',min(r['minimax_resid_hr']for r in prior),'nearest to trial',prior[0])
if __name__=='__main__':run()
