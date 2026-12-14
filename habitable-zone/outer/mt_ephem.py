"""Condition on a discovery alias and propagate phase and period uncertainty.
No timing or other parameters are to be estimated from reserve observations.
"""
from mt_shape import *
from scipy.special import log_ndtr
from me_filter import ephemerides
from me_refine import series
import re
def prior_periods():
    table=defaultdict(set)
    def add(t,value):
        try:p=float(value)
        except (TypeError,ValueError):return
        if p>0 and math.isfinite(p):table[str(t)].add(p)
    for row in getcsv('catalog_hits.csv')+getcsv('derived/tces.csv'):add(row['tic'],row['period'])
    for row in json.loads(gzip.decompress((MT/'public.json.gz').read_bytes())):
        t=str(row['tic'])
        for a in row['planet_parameters']:add(t,a.get('per'))
        for r in row['reports']:
            for v in re.findall(r'"period(?:_days)?"\s*:\s*([0-9.]+)',r['content']):add(t,v)
    return table
def selection():
    rows=readcsv(MT/'shapes.csv.gz');existing=prior_periods()
    counts=Counter();chosen=[];review=[]
    for x in rows:
        if x['keep']!='1'or x['tic']in CAL:continue
        key=(x['tic'],x['sign'])
        p=float(x['period']);q=existing[key[0]]
        offset,a,i,j=min(((abs(p*j/(i*k)-1.),k,i,j)for k in q for i in range(1,7)for j in range(1,7)),default=(np.inf,0.,0,0))
        if offset<.002:reason='known harmonic'
        elif counts[key]>=4:reason='per-star sign cap'
        else:reason='test';chosen.append(x);counts[key]+=1
        review.append(dict(which=x['which'],tic=x['tic'],sign=x['sign'],period=x['period'],reason=reason,prior=a,offset=offset if q else '',i=i,j=j))
    return chosen,review
def profile_shift(b,tc,h,sign,offset):
    width=h/24.;i,j=np.searchsorted(b.tc,[tc-2.6*width,tc+2.6*width])
    x=(b.tc[i:j]-tc)/width;y=b.py[i:j]*sign
    ramp=math.hypot(.16,1./(720.*width))
    q=np.clip(.5+(.5-np.abs(x[None,:]-offset[:,None]))/ramp,0.,1.)
    fit=project(x,q[len(offset)//2],y,b.p.sigma)
    if fit is None:return np.zeros(len(q)),np.zeros(len(q))
    e=fit.flat+fit.d*q[len(offset)//2]
    w=np.minimum(1.,(3.5*fit.sig/np.maximum(abs(e),1.e-9))**2)/fit.sig**2
    X=np.column_stack([np.ones_like(x),x])
    A=np.linalg.inv(X.T@(w[:,None]*X));T=q*w;V=T@X
    den=np.maximum(0.,np.sum(T*q,axis=1)-np.sum((V@A)*V,axis=1))
    num=-T@(y-X@(A@(X.T@(w*y))))
    return num,den
def fit(bank,r):
    x=sample(bank,r);p0=float(r['period']);e=float(r['epoch']);h=.87*float(r['hour']);s=int(r['sign'])
    ii=[v['cycle']for v in x];ref=int(round((min(ii)+max(ii))/2.));span=max(ii)-min(ii);E=e+ref*p0
    assert len(ii)>=2 and span>0
    u,v=np.meshgrid(np.linspace(-.39,.39,53),np.linspace(-.72,.72,57),indexing='ij')
    offset=np.linspace(-.78,.78,105)
    den=np.zeros_like(u);prod=np.zeros_like(u)
    for z in x:
        cx,ww=profile_shift(bank[z['sector']],z['bjd'],h,s,offset)
        d=u+v*(z['cycle']-ref)/span
        den+=np.interp(d,offset,ww);prod+=np.interp(d,offset,cx)
    W=den+1.e-8;Z=prod/np.sqrt(W)
    logp=.62*(.5*Z**2-.5*np.log(W/1.e-8)+log_ndtr(Z))-.5*((u/.235)**2+(v/.44)**2)
    a=np.exp(logp-logp.max());a/=a.sum()
    mu=np.sum(u*a);mv=np.sum(v*a);scale=h/24.
    epoch=E+mu*scale;period=p0+mv*scale/span
    v00=(np.sum(a*(u-mu)**2)+.08**2)*scale**2
    v11=(np.sum(a*(v-mv)**2)+.155**2)*(scale/span)**2
    v01=np.sum(a*(u-mu)*(v-mv))*scale**2/span
    star=info()[0][r['tic']];rad=109.076*float(star['rad'])*math.sqrt(float(r['depth'])*1.e-6)
    return dict(which=r['which'],tic=r['tic'],field=r['field'],obj=star['name']or'2MASS J'+star['tm'],role='prospective',sign=s,epoch_bjd=epoch,period=period,hour=h,v00=v00,v01=v01,v11=v11,jitter_min=3.5,depth_ppm=float(r['depth']),r_proxy=rad,discovery_z=float(r['shape_z']),discovery_n=len(ii),span_cycles=span,reference_cycle=ref,grid_ess=1./np.sum(a*a))
def stamp_time(value):
    x=datetime.datetime.strptime(str(value),'%Y%j%H%M%S').replace(tzinfo=datetime.timezone.utc)
    return x.timestamp()/86400.+2440587.5
def run():
    sel,review=selection();by=defaultdict(list);forecasts=[];epochs=[];use=[]
    for x in sel:by[x['tic']].append(x)
    for t,group in by.items():
        b=get_banks(t)
        for r in group:
            q=fit(b,r);forecasts.append(q)
            kk,tt,ss=series(q)
            for k,t0,sg in zip(kk,tt,ss):
                epochs.append(dict(which=q['which'],cycle=k,BJD_TDB=t0,sigma_day=sg,usable=int(sg*24.<=.70*q['hour'])))
    for r in readcsv(MT/'files.csv'):
        t=r['tic']
        if r['role']!='reserve'or t not in by:continue
        start=stamp_time(r['stamp']);m=dict(start_bjd=start-1.,end_bjd=start+30.);plan=[]
        for q in forecasts:
            if q['tic']!=t:continue
            hits=ephemerides(q,m,0.)
            if any(z[2]<=.70*q['hour']for z in hits):plan.append(q['which'])
        if not plan:continue
        s=info()[0][t];dt=(start-2457389.)/365.25
        ra=float(s['ra'])+float(s['pmra'])*dt/3.6e6/math.cos(math.radians(float(s['dec'])))
        de=float(s['dec'])+float(s['pmdec'])*dt/3.6e6
        url=r['file']
        if r['method']=='tesscut':
            url=f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.8f}&dec={de:.8f}&x=7&y=7&units=px&sector={int(r['sector'])}"
        use.append(dict(**r,targets=' '.join(plan),ra=ra,dec=de,gaia=s['source_id'],source=url))
    dump('selection.csv.gz',review);dump('forecast.csv',forecasts);dump('epochs.csv.gz',epochs);dump('planned.csv',use)
    print('clocks',len(forecasts),Counter(x['sign']for x in forecasts),'hosts',len(by),'visits',len(use),Counter(x['method']for x in use))
    print('selection',Counter((x['sign'],x['reason'])for x in review),'min effective grid',min(x['grid_ess']for x in forecasts))
    for v in forecasts:
        if v['which']in {'MS00091','MS00890','MS02887','MS02571','MS01129'}:
            print(v['which'],v['tic'],v['epoch_bjd'],v['period'],round(v['hour'],3),round(v['r_proxy'],2),round(v['depth_ppm']))
if __name__=='__main__':run()
