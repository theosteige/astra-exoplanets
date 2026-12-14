"""Signed paired-campaign search on six new and four catalog-control SFF products."""
import sys
import json
import numpy as np
import pandas as pd
from c5_sensitivity import event_windows,stat2
from coherent_kernel import search,shape,phase
from coherent_search import controls,clocks,matches
from coherent_data import scale
from m67_data import authorize,roster,load,RESULT,pin
from search import CAD


def save(name,rows):
    b=pd.DataFrame(rows).to_csv(index=False,lineterminator='\n',float_format='%.11g').encode()
    pin(RESULT/(name+'.csv'),b)


def diagnostic(r,data,v):
    items=[(c,t,y,scale(t,y))for c,(t,y)in data.items()]
    key=dict(epic=r.epic,sign=v['sign'],period=v['period'],first=v['first'],last=v['last'],
             duration=v['duration'],profile=v['rating'],radius=v['radius'],flux=v['flux'],ratio=v['ratio'])
    result=dict(**key,accepted=False);events=[];models=[]
    for tag,deg,bound,keep in [('basic',1,4.,False),('curved',2,4.25,False),('narrow',1,2.8,True)]:
        w=event_windows(items,v,degree=deg,bound=bound,preserve=keep)
        q,ev=stat2(w,v)
        if not q:return result,events
        models.append(q)
        events.extend(dict(**key,mode=tag,**a)for a in ev)
        for k in ('z','drop','n','depth','rms','chi','maxshare'):result[tag+'_'+k]=q[k]
        for c in (5,18):
            a=[o for o in ev if o['campaign']==c]
            b=sum(o['err']**(-2)for o in a)
            result[tag+'_'+str(c)]=sum(o['depth']/o['err']**2 for o in a)/np.sqrt(b)if b else -1.e6
    z=min(o['z']for o in models);drop=min(o['drop']for o in models);high=max(o['chi']for o in models)
    seen=min(result[tag+'_'+str(c)]for tag in ('basic','curved','narrow')for c in (5,18))
    radius=r.r*109.076*np.sqrt(max(0.,np.median([o['depth']for o in models]))*1.e-6)
    rank=.37*v['rating']+.36*z+.27*drop-.55*max(0.,np.sqrt(high)-1.50)
    accepted=(z>=4.6 and drop>=2.0 and seen>=1.35 and high<=5. and .22<=radius<=2.82 and
              r.prv*.95<=v['period']<=1.03*r.pem and .37<v['ratio']<1.32 and models[0]['maxshare']<.78)
    result.update(accepted=accepted,rank=rank,minimum=z,weakest=seen,omit=drop,rp=radius)
    return result,events


def calibration(r,data):
    rng=np.random.default_rng(int(r.epic)+73310000)
    for frac in (.11,.42,.68):
        # Match the signed paired algorithm's 73-day upper search bound.
        hi=min(69.,r.pem*.98)
        p=np.exp((1.-frac)*np.log(1.025*r.prv)+frac*np.log(hi))
        d=r.dur_h/24.*(p/r.prg)**(1./3.)*.85
        first=data[5][0][0]+rng.uniform(.3,p-.3)
        hs={c:shape(phase(t,p,first),d)for c,(t,y)in data.items()}
        strength={c:np.linalg.norm(hs[c])/scale(t,y)for c,(t,y)in data.items()}
        norm=np.hypot(*strength.values())
        depth=min(30000.,10./max(norm,1.e-12))
        for s in (1,-1):
            injected={c:(t,y-s*depth*hs[c])for c,(t,y)in data.items()}
            h,_=search(injected,r);clocks(h)
            ok=[v for v in h if v['sign']==s and matches(v,p,first,d)]
            bad=[v for v in h if v['sign']!=s and matches(v,p,first,d)]
            yield dict(epic=r.epic,sign=s,p=p,first=first,d=d,depth=depth,ideal=norm*depth,
                       expected5=strength[5]*depth,expected18=strength[18]*depth,
                       recovered=bool(ok),reverse=bool(bad),rank=min((v['rank']for v in ok),default=None))


def run():
    inventory=json.loads((RESULT/'receipts.json').read_bytes())
    assert len(inventory)==10
    ledger={(z['epic'],z['campaign']):z for z in inventory}
    allhits=[];checks=[];events=[];known=[];tests=[];grids=[]
    for e,r in roster().items():
        data={}
        for c in (5,18):
            data[c],q=load(e,c)
            assert q['sha256']==ledger[e,c]['sha256']
        hits,diagnostics=search(data,r,testing=r.control)
        clocks(hits)
        allhits.extend(dict(epic=e,**v)for v in hits)
        grids.extend(dict(epic=e,**v)for v in diagnostics)
        if r.control:
            known.extend(controls(r,hits));continue
        for v in hits:
            if (v['rating']<4.10 or v['z']<4.65 or v['drop']<1.48 or
                not .15<v['radius']<=3.20 or not .31<v['ratio']<1.45):continue
            row,ev=diagnostic(r,data,v)
            checks.append(row);events.extend(ev)
        tests.extend(calibration(r,data))
    for name,rows in [('hits',allhits),('checks',checks),('events',events),('grid',grids),
                      ('controls',known),('injections',tests)]:save(name,rows)
    print('Control clocks',known)
    print('Trials',len(allhits),'raw fits',len(checks),'injected',sum(int(z['recovered'])for z in tests),len(tests))
    for z in sorted([z for z in checks if z['accepted']],key=lambda z:-z['rank']):
        print(z['epic'],z['sign'],*[round(z[k],4)for k in ('period','first','rp','flux','rank','minimum','weakest')])


if __name__=='__main__':authorize(sys.argv[1]);run()
