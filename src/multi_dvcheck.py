"""Compare official DV locations to actual pixel stamps.
Use TIC coordinate differences for absolute origins. A per-pixel regression
on out-of-event POS_CORR estimates image motion directions independently
of the in-transit pixels. Project those directions and fit the residual.
"""
from multi_residual import *
from multi_dv import DV,ET
from astropy.io import fits
from pathlib import Path
from scipy.linalg import pinvh
OUT=U/'dv';OUT.mkdir(exist_ok=True)
def getval(root,name):
    e=root.find('{*}'+name)
    return float(e.get('value'))
def table(t):
    for p in sorted((DV/str(t)).glob('*_dvr.xml')):
        r=ET.parse(p).getroot()
        for z in r.findall('{*}planetResults'):
            params={q.get('name'):float(q.get('value'))for q in z.find('{*}allTransitsFit').iter()if q.get('name')and q.get('value')}
            if 'orbitalPeriodDays'not in params:continue
            for q in z.findall('{*}differenceImageResults'):
                s=int(q.get('sector'))
                if int(q.get('numberOfTransits'))<1:continue
                pr=q.find('{*}qualityMetric')
                c=q.find('{*}ticCentroidOffsets')
                row=dict(tic=t,file=p.name,sec=s,planet=int(z.get('planetNumber')),period=params['orbitalPeriodDays'],epoch=params['transitEpochBtjd'],duration=params['transitDurationHours'],depth=params['transitDepthPpm'],events=int(q.get('numberOfTransits')),quality=float(pr.get('value')),valid=pr.get('valid')=='true')
                for key,name in [('east','raOffset'),('north','decOffset'),('sky','skyOffset')]:
                    row[key]=getval(c,name);row[key+'_err']=float(c.find('{*}'+name).get('uncertainty'))
                yield row,q
def dvec(t,s,q):
    x=ps.sub(t,s).with_suffix('.wcs')
    h=fits.Header.fromstring(x.read_text(),sep='\n')
    a=data(t,s,'tp')
    n=np.prod(a.shape)
    D=np.full((n,5),np.nan)
    for el in q.findall('{*}differenceImagePixelData'):
        row=int(el.get('ccdRow'))-int(h['CRVAL2P']);col=int(el.get('ccdColumn'))-int(h['CRVAL1P'])
        assert 0<=row<a.shape[0] and 0<=col<a.shape[1]
        v=el.find('{*}meanFluxDifference')
        D[col+row*a.shape[1]]=[float(v.get('value')),float(v.get('uncertainty')),getval(el,'meanFluxForTargetTable'),getval(el,'meanFluxInTransit'),getval(el,'meanFluxOutOfTransit')]
    return D
def gradients(t,s,r,mask,tc,days):
    a=data(t,s,'tp',True)
    X=a.t-tc;ok=(a.ok&(abs(X)>.79*days)&(abs(X)<2.5)&~block(t,a.t,1.65)&(abs(delta(a.t,cand(t).period,cand(t).epoch))>.8*cand(t).days))
    F=a.f[:,mask].astype(float)
    ok&=np.isfinite(F).all(1)
    if sum(ok)<36:return
    z=a.pos[ok,:];z-=np.nanmedian(z,axis=0)
    C=np.c_[basis(X[ok],2),a.sky[ok]-np.median(a.sky[ok]),z]
    H=np.linalg.pinv(C,rcond=1.e-7)
    return (H@F[ok])[-2:].T/r.f
def applyq(u,w,cols):
    Q=np.diag(w)
    # Normalize nuisance columns before pseudoinverse.
    B=cols/np.maximum(np.linalg.norm(cols,axis=0),1e-20)
    u.Q=Q-Q@B@pinvh(B.T@Q@B,rtol=1.e-9)@B.T@Q
    u.Qf=u.Q@u.f
def refit(row,q):
    t=row['tic'];s=row['sec'];a=data(t,s,'tp')
    r=ref(t,s,'tp')
    D=dvec(t,s,q);mask=(np.hypot(r.x,r.y)<4.5)&r.good&(D[:,1]>0.)&np.isfinite(D).all(1)
    D=D[mask];n=len(D)
    tc=row['epoch']+round((np.nanmedian(a.t)-row['epoch'])/row['period'])*row['period']
    if n<25:return
    f=r.f*np.sum(D[:,2]*r.med[mask])/np.sum(r.med[mask]**2)
    h=SimpleNamespace(r=r,M=np.linalg.inv(r.T),emp=r.empirical[mask],lib=r.star[mask],x=r.x[mask],y=r.y[mask],f=D[:,0]/f*1e6)
    w=(f/(1e6*D[:,1]))**2
    bg=np.c_[np.ones(n),h.x,h.y]
    grad=gradients(t,s,r,mask,tc,row['duration']/24.)
    for key in ['no','affine','motion']:
        if key=='motion'and grad is None:continue
        L=bg if key=='affine'else np.c_[bg,grad] if key=='motion'else np.ones((n,1))
        applyq(h,w,L)
        b=fitpos([h]);at_t=stat([h],row['east'],row['north'])
        M=np.c_[L,h.emp]
        j=np.linalg.lstsq(M*np.sqrt(w[:,None]),h.f*np.sqrt(w),rcond=1e-10)[0]
        model=M@j
        yield dict(**row,reduction=key,n=n,ref_flux=f,tc=tc,x=b['east'],y=b['north'],dist=b['sep'],fit_gain=b['gain'],
               target_depth=b['dep'],target_err=b['err'],target_z=b['z'],raw_z=at_t['z'],dlog=b['ll']-at_t['ll'],
               chi=np.mean((h.f-model)**2*w),dx=j[3]/1e6 if key=='motion'else np.nan,dy=j[4]/1e6 if key=='motion'else np.nan)
def check(t,s,tc,mode,extra=False):
    m=cand(t)
    v=deltaimage(t,s,'tp',tc,m,mode=mode,mask=True,control=extra)
    if v is None:return
    prep(v)
    h=fitpos([v])
    center0=stat([v],-2.59467,15.063823)
    return dict(**v.meta,**h,dvscore=center0['z'],dvdl=h['ll']-center0['ll'])
def run():
    rows=[];fit=[];a=[]
    for t in (A,J):
        for row,q in table(t):
            rows.append(row)
            if row['valid']and ps.sub(t,row['sec']).exists()and (CONTROL/f"{t}_{row['sec']}.npz").exists():
                fit.extend(refit(row,q))
        for s in star(t).secs:
            if not ps.sub(t,s).exists():continue
            for tc,i in drops(t,s,'tp'):
                for mode in ('raw','motion','sky','curve','quad'):
                    b=check(t,s,tc,mode)
                    if b:a.append(b)
    x=pd.DataFrame(rows)
    x.to_csv(OUT/'reported.csv',index=False)
    y=pd.DataFrame(fit);y.to_csv(OUT/'refits.csv',index=False)
    z=pd.DataFrame(a);z.to_csv(OUT/'frames.csv',index=False)
    print(y[((y.tic==A)&(y.planet==2))|((y.tic==J)&(y.planet==3)&(y.period>100))][['tic','sec','period','reduction','east','north','x','y','target_depth','target_err','dlog','chi','dx','dy']].round(5).to_string(index=False))
    print(z[(z.tic==A)&(z.s==90)][['mode','east','north','dep','err','gain','dvdl']].round(4).to_string(index=False))
if __name__=='__main__':run()

