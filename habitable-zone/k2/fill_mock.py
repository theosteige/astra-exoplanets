"""Synthetic preflight with a sparse four-sector sequence and an S91-like stamp."""
import sys
import numpy as np
from fill_plan import PLAN,read,save
from fill_kernel import measurements,rank,inspect,alias_grid
from fill_phot import pixels,tglc,template,CAD
from fill_power import interval,sector_time
from imaged_kernel import phase,width


def fake(r,sg):
    rng=np.random.default_rng(int(r.epic))
    multi=r.train==5
    p,e=((34.85731,2324.759)if multi else(8.913456,2388.765))
    d=.91*width(r,p)
    amp=sg*(1050. if multi else 9800.)
    a,b=interval(r.train)[0]
    t=np.arange(a,b,CAD)
    y=rng.normal(0.,abs(amp)*.29,len(t))-amp*template(t,p,e,d,CAD)
    old={'mix':(t,y,CAD),'fc':(t,y,CAD),'ss':(t,y+rng.normal(0.,abs(amp)*.15,len(t)),CAD)}
    products=[]
    if multi:
        for s in (7,34,45,46):
            dt=(30. if s==7 else 10.)/1440.
            t=np.concatenate([np.arange(a,b,dt)for a,b in sector_time(s,.2)])
            arr=np.zeros(len(t),dtype=[('t','f8'),('a','f4'),('p','f4'),('f','i1')])
            arr['t']=t-2167.;arr['f']=rng.random(len(t))<.02
            y=rng.normal(0.,1250.,len(t))-amp*template(t,p,e,d,dt)
            arr['a']=1.+y*1.e-6;arr['p']=1.+(y+rng.normal(0.,400.,len(t)))*1.e-6
            products.append(tglc(arr,s))
    else:
        dt=200./86400.
        t0=sector_time(91,0.)[0][0]
        span=np.arange(t0,t0+28.,dt)
        good=np.logical_or.reduce([(span>a)&(span<b)for a,b in sector_time(91,.4)])
        t=span[good]
        yy,xx=np.indices((7,7));psf=np.exp(-((xx-3.2)**2+(yy-3.34)**2)/1.25);psf/=psf.sum()
        rate=4600.*(1.-amp*template(t,p,e,d,dt)*1.e-6)
        img=200.+np.sin(t*3.)[:,None,None]+rate[:,None,None]*psf+15.*rng.normal(size=(len(t),7,7))
        a=dict(TIME=t-2167.,TIMECORR=np.zeros(len(t)),QUALITY=rng.random(len(t))<.02,FLUX=img)
        m=dict(cadence_days=dt,sector=91,ra=206.,dec=-7.,col_stamp=3.2,row_stamp=3.34)
        products.append(pixels(a,m))
    views,sources=measurements(r,old,products)
    hits,ratings=rank(r,views['main'])
    matched=[h for h in hits if h['sign']==sg and abs(h['period']/p-1.)<.001 and
         abs(phase(e,h['period'],h['epoch']))<.55*d]
    print(r.epic,sg,'matched',len(matched),flush=True)
    if not matched:
        print('Best',hits[:1],flush=True)
        raise RuntimeError('Synthetic clock absent')
    h=max(matched,key=lambda h:h['rating'])
    summary,events,stats=inspect(h,views,sources,[])
    n=sum(1 for trial in alias_grid(r,views['main'],h,stats))
    print('P',h['period'],'z',h['z'],'stable',summary['stable_z'],'n_alias',n,flush=True)
    return dict(epic=r.epic,sign=sg,period=p,epoch=e,found=h['period'],z=h['z'],review=h['review'],
         stress=summary['stress_pass'],stable=summary['stable_z'],aliases=n)


def run():
    data=read(PLAN/'sample.csv')
    test=[]
    for e in ('212663784','211407372'):
        r,=data[data.epic==e].itertuples()
        test.extend(fake(r,sg)for sg in (1,-1))
    save(PLAN/'mock.json',test)


if __name__=='__main__':run()
