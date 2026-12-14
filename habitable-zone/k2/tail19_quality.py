"""An explicitly exploratory matched-coverage rerun on the same K2 observations."""
import gzip,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter
from acquire import sha
from coherent_data import offline,scale
from singlefold_kernel import CAD,phase,shape,search
from singlefold_search import controls,matches
from sparse_event_search import analysis
from tail19_search import periodic,sort
from tail19_data import assigned,inputs,authorize,pin,FOLD

PARENT='ed93c9a3e70f6b5400a7b12f902fa3c1fa883159f8e2b98edad386a84e3f7273'
ROOT=Path('design/quality19')
OUT=FOLD/'quality'
RADS=np.array([.9,1.2,1.5,1.9,2.3])
OUTLIER=1<<24


def allow(digest):
    sys.addaudithook(offline)
    x=(ROOT/'lock.json').read_bytes()
    assert sha(x)==digest and json.loads(x)['parent']==PARENT
    for k,v in json.loads(x)['files'].items():assert sha(Path(k).read_bytes())==v,k
    authorize(PARENT);return assigned()


def save(name,rows):
    b=pd.DataFrame(rows).to_csv(index=False,float_format='%.11g',lineterminator='\n').encode()
    if name in ['fits','events','diagnostics','periods','seeds','grid']:
        pin(OUT/(name+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
    else:pin(OUT/(name+'.csv'),b)


def regular(r,fc,ss,simulation=None):
    c,t,f,_,gaps,q=fc[0];_,u,y,_=ss[0]
    if simulation is not None:
        p,e,d,a=simulation
        f=f-a*shape(phase(t,p,e),d)
        y=y-a*shape(phase(u,p,e),d)
    j=np.clip(np.searchsorted(u,t),1,len(u)-1)
    j-=abs(t-u[j-1])<abs(t-u[j])
    exists=abs(t-u[j])<.0001
    ok=exists&((q==0)|(q==OUTLIER))
    info=dict(epic=r.epic,initial=len(t),matched=int(sum(exists)),good_flags=int(sum(ok)),retained=0)
    if sum(ok)<600:return None,info
    t,f,q,j=t[ok],f[ok],q[ok],j[ok]
    u,y=u[j],y[j]
    assert np.all(np.diff(j)>0)
    a=scale(t,f);b=scale(u,y)
    base=1.e6*(3.25/(109.076*r.r))**2
    x=f-median_filter(f,31,mode='reflect')
    w=y-median_filter(y,31,mode='reflect')
    large=(abs(x)>base+6.*a)|(abs(w)>base+6.*b)
    discordant=abs(x-w)>max(.42*base,8.*np.hypot(a,b))
    keep=~(large|discordant)
    info.update(large=int(sum(large)),discordant=int(sum(discordant)),retained=int(sum(keep)),depth_limit=base)
    if sum(keep)<600:return None,info
    t,f,u,y,q=t[keep],f[keep],u[keep],y[keep],q[keep]
    gaps=np.unique(np.r_[gaps,.5*(t[1:]+t[:-1])[np.diff(t)>1.5*CAD]])
    a=scale(t,f);b=scale(u,y)
    info.update(sigma_fcor=a,sigma_sff=b,fraction_matched=sum(keep)/sum(exists))
    train=t,.75*f+.25*y
    return (train,[(c,t,f,a,gaps,q)],[(c,u,y,b)]),info


def synthetic(r,t):
    rng=np.random.default_rng(r.epic+210000000)
    # Draw once for each discovery star, at arbitrary transit phase.
    # No conditioning on sampling, injection S/N, period score or recovery.
    p=np.exp(rng.uniform(np.log(r.prv),np.log(r.pem)))
    e=t[0]+rng.random()*p
    d=1.815/24.*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-rng.uniform(.025,.925)**2)
    rad=float(RADS[r.epic%len(RADS)])
    return p,e,d,rad


def calibrate(r,fc,ss):
    t=fc[0][1]
    p,e,d,rad=synthetic(r,t);amp=(rad/(r.r*109.076))**2*1.e6
    n=int(np.floor((t[-1]-e)/p))+1
    for sg in (1,-1):
        data,m=regular(r,fc,ss,(p,e,d,sg*amp))
        z=dict(epic=r.epic,sign=sg,p=p,epoch=e,d=d,radius=rad,depth=amp,opportunities=n,
               retained=m['retained'],sampled=0,est_snr=0.,period_seed=False,period_match=False,
               single_match=False,double_match=False,opposite=False,recovered=False)
        if data is None or n<=0:
            yield z;continue
        train,a,b=data
        t,y=train
        h=shape(phase(t,p,e),d)
        z['sampled']=len(np.unique(np.rint((t[h>.2]-e)/p)))
        z['est_snr']=amp*np.sqrt(h@h)/scale(t,y)
        if z['sampled']==0:
            yield z;continue
        hits,grid=search(train,r)
        z['period_seed']=any(v['sign']==sg and matches(v,p,e,d)for v in hits)
        clocks=[item for item,_ in periodic(r,train,a,b,hits)if item['accepted']]
        _,_,single,double=analysis(r,train,a,b)
        def correct(k):
            folded=any(v['sign']==k and abs(v['p']/p-1.)<.003 and
              max(abs(phase(v['first']+i*v['p'],p,e))for i in [0,v['cycles']])<.68*d for v in clocks)
            isolated=any(v['sign']==k and abs(phase(v['tc'],p,e))<.53*d for v in single)
            two=any(v['sign']==k and abs(v['p']/p-1.)<.003 and
              max(abs(phase(v[j],p,e))for j in ['a','b'])<.53*d for v in double)
            return folded,isolated,two
        z['period_match'],z['single_match'],z['double_match']=correct(sg)
        z['recovered']=z['period_match']or z['single_match']or z['double_match']
        z['opposite']=any(correct(-sg))
        yield z


def run(digest):
    listing=allow(digest)
    inventory=pd.read_csv(FOLD/'inventory.csv')
    assert len(listing)==len(inventory)==149 and set(inventory.epic)==set(listing)
    start=time.monotonic()
    d={k:[]for k in 'quality controls periods grid fits events seeds diagnostics single double injections'.split()}
    for j,(e,(r,v))in enumerate(listing.items(),1):
        _,fc,ss,meta=inputs(e,r.train[0])
        m=inventory[inventory.epic==e].iloc[0]
        assert meta['fcor_sha']==m.fcor_sha and meta['sff_sha']==m.sff_sha
        data,row=regular(r,fc,ss)
        d['quality'].append(row)
        if r.role=='discovery':d['injections'].extend(calibrate(r,fc,ss))
        if data is None:
            if r.role=='positive_control':raise ValueError('Unusable control '+str(e))
            continue
        train,a,b=data
        h,s=search(train,r)
        d['grid'].extend(dict(epic=e,**x)for x in s)
        d['periods'].extend(dict(epic=e,**x)for x in h)
        if r.role=='positive_control':
            k=controls(r,h,a,b);d['controls'].extend(k)
            for x in k:print('Control',x['name'],x['dip_rank'],x['rise_rank'],flush=True)
            continue
        for item,events in periodic(r,train,a,b,h):
            d['fits'].append(item);d['events'].extend(events)
            if item['accepted']:print('Fold',e,item['sign'],*[round(item[k],4)for k in ('p','rp','rank_score')],flush=True)
        seeds,diag,sing,double=analysis(r,train,a,b)
        d['seeds'].extend(dict(epic=e,**x)for x in seeds)
        d['diagnostics'].extend(diag);d['single'].extend(sing);d['double'].extend(double)
        for label,w in [('single',sing),('double',double)]:
            for x in sort(w,'rank')[:2]:print(label,e,x['sign'],x.get('p',x.get('tc')),x['rank'],flush=True)
        if j%20==0:print('Completed',j,'after',round(time.monotonic()-start,1),'s',flush=True)
    assert len(d['controls'])==8 and len(d['injections'])==290
    d['leaders']=[];seen=set()
    for v in sort([x for x in d['fits']if x['accepted']],'rank_score'):
        k=v['epic'],v['sign']
        if k not in seen:d['leaders'].append(v);seen.add(k)
    for k in ('single','double'):d[k]=sort(d[k],'rank')
    for k,x in d.items():save(k,x)
    print({k:len(x)for k,x in d.items()},flush=True)


if __name__=='__main__':run(sys.argv[1])
